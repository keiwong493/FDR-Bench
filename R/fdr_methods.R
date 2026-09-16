validate_survival_inputs <- function(X, time, status) {
  X <- as.matrix(X)
  if (!is.numeric(X) || any(!is.finite(X))) {
    stop("X must be a finite numeric matrix.", call. = FALSE)
  }
  if (!is.numeric(time) || any(!is.finite(time)) || any(time <= 0)) {
    stop("time must be a positive finite numeric vector.", call. = FALSE)
  }
  if (!all(status %in% c(0, 1))) {
    stop("status must contain only 0 (censored) and 1 (event).", call. = FALSE)
  }
  if (length(time) != nrow(X) || length(status) != nrow(X)) {
    stop("X, time, and status must have the same number of observations.", call. = FALSE)
  }
  invisible(TRUE)
}

make_names <- function(prefix, n) paste0(prefix, seq_len(n))

criterion_multiplier <- function(criterion, n) {
  match.arg(criterion, c("bic", "aic"))
  if (criterion == "bic") log(n) else 2
}

information_criterion <- function(loss, degrees_of_freedom, n, criterion) {
  loss + criterion_multiplier(criterion, n) * degrees_of_freedom
}

glmnet_cox_loss <- function(fit) fit$nulldev * (1 - fit$dev.ratio)

#' Fit one penalized Cox model and select its tuning level by an information criterion.
#'
#' @param X Numeric design matrix. Unpenalized covariates can be included with a zero penalty factor.
#' @param y A `Surv` object containing observed time and event status.
#' @param penalty Cox learner: `lasso`, `enet`, `alasso`, `aenet`, `mcp`, or `scad`.
#' @param penalty_factor Per-column penalty multipliers; use zero for forced-in covariates.
#' @param criterion Tuning criterion: `bic` or `aic`.
#' @param alpha_grid Candidate elastic-net mixing values for ENet and AdaENet.
fit_penalized_cox <- function(X, y, penalty, penalty_factor,
                              criterion = c("bic", "aic"),
                              alpha_grid = seq(0.1, 0.9, by = 0.1)) {
  criterion <- match.arg(criterion)
  penalty <- match.arg(penalty, c("lasso", "enet", "alasso", "aenet", "mcp", "scad"))
  X <- as.matrix(X)
  n <- nrow(X)
  selected_factor <- penalty_factor

  if (penalty %in% c("alasso", "aenet")) {
    ridge_fit <- glmnet::glmnet(
      X, y, family = "cox", alpha = 0, standardize = TRUE,
      penalty.factor = penalty_factor
    )
    ridge_ic <- information_criterion(
      glmnet_cox_loss(ridge_fit), ridge_fit$df, n, criterion
    )
    ridge_beta <- as.numeric(coef(ridge_fit, s = ridge_fit$lambda[which.min(ridge_ic)]))
    selected_factor <- penalty_factor / (abs(ridge_beta) + 1e-5)
  }

  if (penalty %in% c("lasso", "alasso")) {
    fit <- glmnet::glmnet(
      X, y, family = "cox", alpha = 1, standardize = TRUE,
      penalty.factor = selected_factor
    )
    ic <- information_criterion(glmnet_cox_loss(fit), fit$df, n, criterion)
    index <- which.min(ic)
    return(list(
      coefficients = as.numeric(coef(fit, s = fit$lambda[index])),
      alpha = 1,
      criterion_value = ic[index]
    ))
  }

  if (penalty %in% c("enet", "aenet")) {
    candidates <- lapply(alpha_grid, function(alpha) {
      fit <- glmnet::glmnet(
        X, y, family = "cox", alpha = alpha, standardize = TRUE,
        penalty.factor = selected_factor
      )
      ic <- information_criterion(glmnet_cox_loss(fit), fit$df, n, criterion)
      index <- which.min(ic)
      list(
        coefficients = as.numeric(coef(fit, s = fit$lambda[index])),
        alpha = alpha,
        criterion_value = ic[index]
      )
    })
    return(candidates[[which.min(vapply(candidates, `[[`, numeric(1), "criterion_value"))]])
  }

  fit <- ncvreg::ncvsurv(
    X, y, penalty = toupper(penalty), penalty.factor = selected_factor
  )
  degrees_of_freedom <- colSums(fit$beta != 0)
  ic <- information_criterion(fit$loss, degrees_of_freedom, n, criterion)
  index <- which.min(ic)
  list(
    coefficients = as.numeric(fit$beta[, index]),
    alpha = NA_real_,
    criterion_value = ic[index]
  )
}

#' Calculate the adaptive FDR threshold from signed feature statistics.
#'
#' @param W Numeric feature statistics with positive values favoring selection.
#' @param fdr_target Nominal FDR level, strictly between zero and one.
#' @param offset Numerator offset of zero or one; one is more conservative.
fdr_threshold <- function(W, fdr_target = 0.1, offset = 1) {
  if (!is.numeric(fdr_target) || length(fdr_target) != 1 || fdr_target <= 0 || fdr_target >= 1) {
    stop("fdr_target must be a number strictly between 0 and 1.", call. = FALSE)
  }
  if (!(offset %in% c(0, 1))) {
    stop("offset must be 0 or 1.", call. = FALSE)
  }
  thresholds <- sort(unique(c(abs(W), 0)))
  estimated_fdp <- vapply(
    thresholds,
    function(threshold) (offset + sum(W <= -threshold)) / max(1, sum(W >= threshold)),
    numeric(1)
  )
  valid <- which(estimated_fdp <= fdr_target)
  if (length(valid) == 0) Inf else thresholds[valid[1]]
}

#' Construct a mirror statistic from screening and estimation coefficients.
#'
#' @param beta_screen Penalized-Cox coefficients from the first data split.
#' @param beta_estimate Unpenalized Cox coefficients from the second split.
#' @param aggregation Mirror function: `times`, `min`, or `plus`.
split_statistic <- function(beta_screen, beta_estimate,
                            aggregation = c("times", "min", "plus")) {
  aggregation <- match.arg(aggregation)
  sign_term <- sign(beta_screen * beta_estimate)
  if (aggregation == "times") return(sign_term * abs(beta_screen) * abs(beta_estimate))
  if (aggregation == "min") return(2 * sign_term * pmin(abs(beta_screen), abs(beta_estimate)))
  sign_term * (abs(beta_screen) + abs(beta_estimate))
}

cox_adjusted_p <- function(X, time, status, X_cov = NULL,
                           fdr_target = 0.05, adjust_method = c("BH", "BY")) {
  adjust_method <- match.arg(adjust_method)
  X <- as.matrix(X)
  validate_survival_inputs(X, time, status)
  feature_names <- make_names("V", ncol(X))
  has_covariates <- !is.null(X_cov) && ncol(as.matrix(X_cov)) > 0

  if (has_covariates) {
    X_cov <- as.matrix(X_cov)
    if (nrow(X_cov) != nrow(X)) stop("X_cov must have the same number of rows as X.", call. = FALSE)
    covariate_names <- make_names("C", ncol(X_cov))
  }

  p_values <- vapply(seq_len(ncol(X)), function(index) {
    if (has_covariates) {
      data <- data.frame(
        time = time, status = status, V = X[, index],
        stats::setNames(as.data.frame(X_cov), covariate_names), check.names = FALSE
      )
      formula <- stats::as.formula(
        paste("survival::Surv(time, status) ~ V +", paste(covariate_names, collapse = " + "))
      )
    } else {
      data <- data.frame(time = time, status = status, V = X[, index])
      formula <- survival::Surv(time, status) ~ V
    }
    fit <- survival::coxph(formula, data = data)
    unname(summary(fit)$coefficients["V", "Pr(>|z|)"])
  }, numeric(1))

  adjusted <- stats::p.adjust(p_values, method = adjust_method)
  list(p_adjusted = adjusted, selected = which(adjusted < fdr_target))
}

cox_bh <- function(X, time, status, X_cov = NULL, fdr_target = 0.05) {
  cox_adjusted_p(X, time, status, X_cov, fdr_target, "BH")
}

cox_by <- function(X, time, status, X_cov = NULL, fdr_target = 0.05) {
  cox_adjusted_p(X, time, status, X_cov, fdr_target, "BY")
}

feature_covariance <- function(X) {
  n <- nrow(X)
  means <- colMeans(X)
  covariance <- (crossprod(X) - n * tcrossprod(means)) / (n - 1)
  standard_deviation <- sqrt(diag(covariance))
  correlation <- covariance / tcrossprod(standard_deviation)
  correlation[!is.finite(correlation)] <- 0
  covariance[!is.finite(covariance)] <- 0
  list(covariance = covariance, correlation = correlation)
}

cross_covariance <- function(X, Y) {
  n <- nrow(X)
  (crossprod(X, Y) - n * tcrossprod(colMeans(X), colMeans(Y))) / (n - 1)
}

#' Create correlation-aware SCIT knockoffs.
#'
#' @param X Numeric protein matrix with participants in rows.
#' @param M Number of knockoff copies to construct.
#' @param corr_max Maximum within-cluster absolute correlation for the local construction.
scit_knockoffs <- function(X, M = 1, corr_max = 0.75) {
  X <- as.matrix(X)
  n <- nrow(X)
  p <- ncol(X)
  covariance_info <- feature_covariance(X)
  correlation <- covariance_info$correlation
  covariance <- covariance_info$covariance
  distance <- stats::as.dist(1 - abs(correlation))
  clusters <- if (p > 1) {
    stats::cutree(stats::hclust(distance, method = "single"), h = 1 - corr_max)
  } else {
    1
  }

  knockoffs <- array(0, dim = c(n, p, M))
  processed <- integer(0)

  for (cluster in unique(clusters)) {
    cluster_columns <- which(clusters == cluster)
    fitted_cluster <- matrix(NA_real_, n, length(cluster_columns))
    residual_cluster <- matrix(NA_real_, n, length(cluster_columns))

    for (feature in cluster_columns) {
      correlation_to_feature <- abs(correlation[feature, ])
      correlation_to_feature[cluster_columns] <- 0
      neighbor_count <- min(
        sum(correlation_to_feature > 0.001),
        floor(n^(1 / 3))
      )
      neighbors <- setdiff(order(correlation_to_feature, decreasing = TRUE)[seq_len(neighbor_count)], feature)
      response <- X[, feature]

      if (length(neighbors) == 0) {
        fitted <- rep(mean(response), n)
      } else {
        neighbor_data <- X[, neighbors, drop = FALSE]
        existing_neighbors <- intersect(neighbors, processed)
        existing_knockoffs <- if (length(existing_neighbors) > 0) {
          do.call(cbind, lapply(seq_len(M), function(iteration) {
            matrix(
              knockoffs[, existing_neighbors, iteration],
              nrow = n,
              ncol = length(existing_neighbors)
            )
          }))
        } else {
          matrix(0, n, 0)
        }

        covariance_neighbors <- covariance[neighbors, neighbors, drop = FALSE]
        covariance_cross <- if (ncol(existing_knockoffs) > 0) {
          cross_covariance(neighbor_data, existing_knockoffs)
        } else {
          matrix(0, ncol(neighbor_data), 0)
        }
        covariance_existing <- if (ncol(existing_knockoffs) > 0) {
          feature_covariance(existing_knockoffs)$covariance
        } else {
          matrix(0, 0, 0)
        }
        design_covariance <- rbind(
          cbind(covariance_neighbors, covariance_cross),
          cbind(t(covariance_cross), covariance_existing)
        )
        design_covariance <- rbind(
          c(1, rep(0, ncol(design_covariance))),
          cbind(0, design_covariance)
        )
        response_covariance <- c(
          mean(response),
          as.numeric(crossprod(neighbor_data, response) / n - colMeans(neighbor_data) * mean(response))
        )
        if (ncol(existing_knockoffs) > 0) {
          response_covariance <- c(
            response_covariance,
            as.numeric(crossprod(existing_knockoffs, response) / n - colMeans(existing_knockoffs) * mean(response))
          )
        }

        principal_components <- stats::princomp(covmat = design_covariance)
        retained <- which(cumsum(principal_components$sdev^2) / sum(principal_components$sdev^2) >= 0.999)[1]
        usable <- intersect(seq_len(retained), which(principal_components$sdev > 0))
        inverse <- principal_components$loadings[, usable, drop = FALSE] %*%
          (principal_components$sdev[usable]^(-2) * t(principal_components$loadings[, usable, drop = FALSE]))
        coefficients <- inverse %*% response_covariance

        fitted <- as.vector(coefficients[1] +
          neighbor_data %*% coefficients[seq_len(ncol(neighbor_data)) + 1] -
          sum(colMeans(neighbor_data) * coefficients[seq_len(ncol(neighbor_data)) + 1]))
        coefficient_start <- ncol(neighbor_data) + 1
        for (iteration in seq_len(M)) {
          existing_for_iteration <- if (length(existing_neighbors) > 0) {
            matrix(
              knockoffs[, existing_neighbors, iteration],
              nrow = n,
              ncol = length(existing_neighbors)
            )
          } else {
            matrix(0, n, 0)
          }
          if (ncol(existing_for_iteration) > 0) {
            coefficient_end <- coefficient_start + ncol(existing_for_iteration)
            fitted <- fitted + as.vector(
              existing_for_iteration %*% coefficients[(coefficient_start + 1):coefficient_end] -
                sum(colMeans(existing_for_iteration) * coefficients[(coefficient_start + 1):coefficient_end])
            )
            coefficient_start <- coefficient_end
          }
        }
      }

      position <- match(feature, cluster_columns)
      fitted_cluster[, position] <- fitted
      residual_cluster[, position] <- response - fitted
      processed <- c(processed, feature)
    }

    permutations <- vapply(seq_len(M), function(iteration) sample.int(n), integer(n))
    for (iteration in seq_len(M)) {
      knockoffs[, cluster_columns, iteration] <-
        fitted_cluster + residual_cluster[permutations[, iteration], , drop = FALSE]
    }
  }
  knockoffs
}

as_knockoff_matrix <- function(object) {
  if (is.list(object) && !is.null(object$Xk)) as.matrix(object$Xk) else as.matrix(object)
}

#' Generate one or more knockoff matrices.
#'
#' @param X Numeric protein matrix with participants in rows.
#' @param M Number of independent knockoff copies.
#' @param knockoff_method `Model-X`, `Fixed-X`, or the local `SCIT` construction.
#' @param corr_max SCIT clustering threshold; ignored by Model-X and Fixed-X.
#' @param seed Random seed for reproducible knockoff generation.
make_knockoffs <- function(X, M = 1,
                           knockoff_method = c("Model-X", "Fixed-X", "SCIT"),
                           corr_max = 0.75, seed = 1) {
  knockoff_method <- match.arg(knockoff_method)
  X <- as.matrix(X)
  n <- nrow(X)
  p <- ncol(X)
  if (knockoff_method == "SCIT") {
    set.seed(seed)
    return(scit_knockoffs(X, M, corr_max))
  }

  output <- array(0, dim = c(n, p, M))
  for (iteration in seq_len(M)) {
    set.seed(seed * iteration + 12345)
    output[, , iteration] <- if (knockoff_method == "Fixed-X") {
      as_knockoff_matrix(knockoff::create.fixed(X))
    } else {
      as_knockoff_matrix(knockoff::create.second_order(X))
    }
  }
  output
}

aggregate_inclusion_rates <- function(selection_matrix, fdr_target) {
  inclusion_rate <- colMeans(selection_matrix)
  positive <- which(inclusion_rate > 0)
  if (length(positive) == 0) return(list(selected = integer(0), inclusion_rate = inclusion_rate))

  low_to_high <- positive[order(inclusion_rate[positive])]
  removed <- integer(0)
  running_total <- 0
  for (index in low_to_high) {
    if (running_total + inclusion_rate[index] > fdr_target) break
    removed <- c(removed, index)
    running_total <- running_total + inclusion_rate[index]
  }
  list(selected = sort(setdiff(positive, removed)), inclusion_rate = inclusion_rate)
}

#' Select proteins with a single knockoff analysis.
#'
#' @param X Numeric protein matrix with participants in rows and proteins in columns.
#' @param time Positive observed follow-up times.
#' @param status Event indicators coded as one for events and zero for censoring.
#' @param X_cov Optional unpenalized adjustment-covariate matrix.
#' @param fdr_target Nominal FDR level for knockoff thresholding.
#' @param knockoff_method Knockoff generator: `Model-X`, `Fixed-X`, or `SCIT`.
#' @param corr_max SCIT clustering threshold; ignored for other knockoff generators.
#' @param offset Threshold offset of zero or one; zero matches the article analysis.
#' @param penalty Penalized Cox learner used to create feature importance scores.
#' @param alpha_grid Candidate elastic-net mixing values for ENet and AdaENet.
#' @param criterion Information criterion for regularization tuning: `bic` or `aic`.
#' @param seed Random seed controlling knockoff construction.
ko_fdr <- function(X, time, status, X_cov = NULL, fdr_target = 0.05,
                   knockoff_method = c("Model-X", "Fixed-X", "SCIT"),
                   corr_max = 0.75, offset = 1,
                   penalty = c("lasso", "enet", "alasso", "aenet", "mcp", "scad"),
                   alpha_grid = seq(0.1, 0.9, by = 0.1),
                   criterion = c("bic", "aic"), seed = 1) {
  knockoff_method <- match.arg(knockoff_method)
  penalty <- match.arg(penalty)
  criterion <- match.arg(criterion)
  X <- as.matrix(X)
  validate_survival_inputs(X, time, status)
  p <- ncol(X)
  X_knockoff <- make_knockoffs(X, 1, knockoff_method, corr_max, seed)[, , 1]
  y <- survival::Surv(time, status)

  if (!is.null(X_cov)) {
    X_cov <- as.matrix(X_cov)
    design <- cbind(X, X_knockoff, X_cov)
    penalty_factor <- c(rep(1, 2 * p), rep(0, ncol(X_cov)))
  } else {
    design <- cbind(X, X_knockoff)
    penalty_factor <- rep(1, 2 * p)
  }

  fit <- fit_penalized_cox(design, y, penalty, penalty_factor, criterion, alpha_grid)
  z_original <- abs(fit$coefficients[seq_len(p)])
  z_knockoff <- abs(fit$coefficients[p + seq_len(p)])
  W <- z_original - z_knockoff
  threshold <- fdr_threshold(W, fdr_target, offset)
  list(
    W = W,
    selected = which(W >= threshold),
    threshold = threshold,
    z_original = z_original,
    z_knockoff = z_knockoff,
    alpha = fit$alpha,
    criterion_value = fit$criterion_value
  )
}

#' Select proteins by aggregating repeated knockoff analyses.
#'
#' @param X Numeric protein matrix with participants in rows and proteins in columns.
#' @param time Positive observed follow-up times.
#' @param status Event indicators coded as one for events and zero for censoring.
#' @param X_cov Optional unpenalized adjustment-covariate matrix.
#' @param M Number of independent knockoff analyses to aggregate.
#' @param fdr_target Nominal FDR level for each knockoff analysis and final aggregation.
#' @param knockoff_method Knockoff generator: `Model-X`, `Fixed-X`, or `SCIT`.
#' @param corr_max SCIT clustering threshold; ignored for other knockoff generators.
#' @param offset Threshold offset of zero or one; zero matches the article analysis.
#' @param penalty Penalized Cox learner used to create feature importance scores.
#' @param alpha_grid Candidate elastic-net mixing values for ENet and AdaENet.
#' @param criterion Information criterion for regularization tuning: `bic` or `aic`.
#' @param seed Random seed controlling the repeated knockoff constructions.
mko_fdr <- function(X, time, status, X_cov = NULL, M = 10, fdr_target = 0.05,
                    knockoff_method = c("Model-X", "Fixed-X", "SCIT"),
                    corr_max = 0.75, offset = 1,
                    penalty = c("lasso", "enet", "alasso", "aenet", "mcp", "scad"),
                    alpha_grid = seq(0.1, 0.9, by = 0.1),
                    criterion = c("bic", "aic"), seed = 1) {
  knockoff_method <- match.arg(knockoff_method)
  penalty <- match.arg(penalty)
  criterion <- match.arg(criterion)
  X <- as.matrix(X)
  validate_survival_inputs(X, time, status)
  p <- ncol(X)
  y <- survival::Surv(time, status)
  knockoffs <- make_knockoffs(X, M, knockoff_method, corr_max, seed)
  W <- matrix(0, M, p)
  selection_matrix <- matrix(0, M, p)

  for (iteration in seq_len(M)) {
    if (!is.null(X_cov)) {
      X_cov <- as.matrix(X_cov)
      design <- cbind(X, knockoffs[, , iteration], X_cov)
      penalty_factor <- c(rep(1, 2 * p), rep(0, ncol(X_cov)))
    } else {
      design <- cbind(X, knockoffs[, , iteration])
      penalty_factor <- rep(1, 2 * p)
    }
    fit <- fit_penalized_cox(design, y, penalty, penalty_factor, criterion, alpha_grid)
    W[iteration, ] <- abs(fit$coefficients[seq_len(p)]) - abs(fit$coefficients[p + seq_len(p)])
    threshold <- fdr_threshold(W[iteration, ], fdr_target, offset)
    selected <- which(W[iteration, ] >= threshold)
    if (length(selected) > 0) selection_matrix[iteration, selected] <- 1 / length(selected)
  }

  aggregated <- aggregate_inclusion_rates(selection_matrix, fdr_target)
  list(W = W, selected = aggregated$selected, inclusion_rate = aggregated$inclusion_rate)
}

split_indices <- function(status, prop, seed) {
  if (!is.numeric(prop) || length(prop) != 1 || prop <= 0 || prop >= 1) {
    stop("prop must be strictly between 0 and 1.", call. = FALSE)
  }
  set.seed(seed)
  sample_group <- function(index) {
    if (length(index) < 2) return(index)
    sample(index, floor(prop * length(index)), replace = FALSE)
  }
  screening <- sort(c(sample_group(which(status == 1)), sample_group(which(status == 0))))
  list(screening = screening, estimation = setdiff(seq_along(status), screening))
}

#' Select proteins with one split-sample mirror-statistic analysis.
#'
#' @param X Numeric protein matrix with participants in rows and proteins in columns.
#' @param time Positive observed follow-up times.
#' @param status Event indicators coded as one for events and zero for censoring.
#' @param X_cov Optional unpenalized adjustment-covariate matrix.
#' @param fdr_target Nominal FDR level for mirror-statistic thresholding.
#' @param prop Fraction of events and censored observations assigned to the screening split.
#' @param aggregation Mirror function: `times`, `min`, or `plus`.
#' @param offset Threshold offset of zero or one; zero matches the article analysis.
#' @param penalty Penalized Cox learner used in the screening split.
#' @param alpha_grid Candidate elastic-net mixing values for ENet and AdaENet.
#' @param criterion Information criterion for regularization tuning: `bic` or `aic`.
#' @param seed Random seed controlling the stratified data split.
ds_fdr <- function(X, time, status, X_cov = NULL, fdr_target = 0.05,
                   prop = 2 / 3, aggregation = c("times", "min", "plus"),
                   offset = 1,
                   penalty = c("lasso", "enet", "alasso", "aenet", "mcp", "scad"),
                   alpha_grid = seq(0.1, 0.9, by = 0.1),
                   criterion = c("bic", "aic"), seed = 1) {
  penalty <- match.arg(penalty)
  aggregation <- match.arg(aggregation)
  criterion <- match.arg(criterion)
  X <- as.matrix(X)
  validate_survival_inputs(X, time, status)
  p <- ncol(X)
  feature_names <- make_names("V", p)
  colnames(X) <- feature_names

  if (!is.null(X_cov)) {
    X_cov <- as.matrix(X_cov)
    if (nrow(X_cov) != nrow(X)) stop("X_cov must have the same number of rows as X.", call. = FALSE)
    covariate_names <- make_names("C", ncol(X_cov))
    colnames(X_cov) <- covariate_names
    design <- cbind(X, X_cov)
    penalty_factor <- c(rep(1, p), rep(0, ncol(X_cov)))
  } else {
    covariate_names <- character(0)
    design <- X
    penalty_factor <- rep(1, p)
  }

  splits <- split_indices(status, prop, seed)
  screening <- splits$screening
  estimation <- splits$estimation
  if (length(screening) < 2 || length(estimation) < 2 || sum(status[estimation]) == 0) {
    stop("The requested split does not leave enough observations and events for both stages.", call. = FALSE)
  }

  fit <- fit_penalized_cox(
    design[screening, , drop = FALSE], survival::Surv(time[screening], status[screening]),
    penalty, penalty_factor, criterion, alpha_grid
  )
  beta_screen <- fit$coefficients[seq_len(p)]
  screened_features <- which(beta_screen != 0)
  beta_estimate <- rep(0, p)

  if (length(screened_features) > 0) {
    selected_names <- feature_names[screened_features]
    data <- data.frame(
      time = time[estimation], status = status[estimation],
      X[estimation, screened_features, drop = FALSE], check.names = FALSE
    )
    if (!is.null(X_cov)) {
      data <- cbind(data, X_cov[estimation, , drop = FALSE])
      terms <- c(selected_names, covariate_names)
    } else {
      terms <- selected_names
    }
    formula <- stats::as.formula(
      paste("survival::Surv(time, status) ~", paste(terms, collapse = " + "))
    )
    stage_two <- tryCatch(survival::coxph(formula, data = data), error = function(error) NULL)
    if (!is.null(stage_two)) {
      coefficients <- stats::coef(stage_two)[selected_names]
      coefficients[is.na(coefficients)] <- 0
      beta_estimate[screened_features] <- coefficients
    }
  }

  W <- split_statistic(beta_screen, beta_estimate, aggregation)
  threshold <- fdr_threshold(W, fdr_target, offset)
  list(
    W = W,
    selected = which(W >= threshold),
    threshold = threshold,
    beta_screen = beta_screen,
    beta_estimate = beta_estimate,
    alpha = fit$alpha,
    criterion_value = fit$criterion_value
  )
}

#' Select proteins by aggregating repeated split-sample analyses.
#'
#' @param X Numeric protein matrix with participants in rows and proteins in columns.
#' @param time Positive observed follow-up times.
#' @param status Event indicators coded as one for events and zero for censoring.
#' @param X_cov Optional unpenalized adjustment-covariate matrix.
#' @param M Number of independent data splits to aggregate.
#' @param fdr_target Nominal FDR level for each split and final aggregation.
#' @param prop Fraction of observations assigned to each screening split.
#' @param aggregation Mirror function: `times`, `min`, or `plus`.
#' @param offset Threshold offset of zero or one; zero matches the article analysis.
#' @param penalty Penalized Cox learner used in each screening split.
#' @param alpha_grid Candidate elastic-net mixing values for ENet and AdaENet.
#' @param criterion Information criterion for regularization tuning: `bic` or `aic`.
#' @param seed Base random seed; each repeated split uses a derived seed.
mds_fdr <- function(X, time, status, X_cov = NULL, M = 10, fdr_target = 0.05,
                    prop = 2 / 3, aggregation = c("times", "min", "plus"),
                    offset = 1,
                    penalty = c("lasso", "enet", "alasso", "aenet", "mcp", "scad"),
                    alpha_grid = seq(0.1, 0.9, by = 0.1),
                    criterion = c("bic", "aic"), seed = 1) {
  aggregation <- match.arg(aggregation)
  penalty <- match.arg(penalty)
  criterion <- match.arg(criterion)
  X <- as.matrix(X)
  validate_survival_inputs(X, time, status)
  p <- ncol(X)
  W <- matrix(0, M, p)
  beta_screen <- matrix(0, M, p)
  beta_estimate <- matrix(0, M, p)
  selection_matrix <- matrix(0, M, p)

  for (iteration in seq_len(M)) {
    result <- ds_fdr(
      X, time, status, X_cov, fdr_target, prop, aggregation, offset,
      penalty, alpha_grid, criterion, seed * iteration
    )
    W[iteration, ] <- result$W
    beta_screen[iteration, ] <- result$beta_screen
    beta_estimate[iteration, ] <- result$beta_estimate
    if (length(result$selected) > 0) {
      selection_matrix[iteration, result$selected] <- 1 / length(result$selected)
    }
  }

  aggregated <- aggregate_inclusion_rates(selection_matrix, fdr_target)
  list(
    W = W,
    selected = aggregated$selected,
    inclusion_rate = aggregated$inclusion_rate,
    beta_screen = beta_screen,
    beta_estimate = beta_estimate
  )
}

#' Run the complete prescreening and multivariable FDR-selection workflow.
#'
#' @param X Numeric protein matrix with participants in rows and proteins in columns.
#' @param time Positive observed follow-up times.
#' @param status Event indicators coded as one for events and zero for censoring.
#' @param X_cov Optional unpenalized adjustment-covariate matrix.
#' @param M Number of repetitions for MKO or MDS; ignored by KO and DS.
#' @param fdr_target Nominal FDR level of the final multivariable procedure.
#' @param fdr_method Method code: `ko`, `mko`, `ds`, or `mds`.
#' @param preselection Marginal Cox prescreening adjustment: `BH` or `BY`.
#' @param fdr_pre FDR level for prescreening before the multivariable analysis.
#' @param knockoff_method Knockoff generator for KO and MKO: `Model-X`, `Fixed-X`, or `SCIT`.
#' @param corr_max SCIT clustering threshold; ignored by Model-X and Fixed-X.
#' @param prop Fraction of observations assigned to the DS/MDS screening split.
#' @param aggregation Mirror function for DS/MDS: `times`, `min`, or `plus`.
#' @param offset Threshold offset of zero or one; zero matches the article analysis.
#' @param penalty Penalized Cox learner: `lasso`, `enet`, `alasso`, `aenet`, `mcp`, or `scad`.
#' @param alpha_grid Candidate elastic-net mixing values for ENet and AdaENet.
#' @param criterion Information criterion for regularization tuning: `bic` or `aic`.
#' @param seed Base random seed for all stochastic steps.
run_fdr_selection <- function(X, time, status, X_cov = NULL, M = 10,
                              fdr_target = 0.05,
                              fdr_method = c("ko", "mko", "ds", "mds"),
                              preselection = c("BH", "BY"), fdr_pre = 0.2,
                              knockoff_method = c("Model-X", "Fixed-X", "SCIT"),
                              corr_max = 0.75, prop = 2 / 3,
                              aggregation = c("times", "min", "plus"),
                              offset = 1,
                              penalty = c("lasso", "enet", "alasso", "aenet", "mcp", "scad"),
                              alpha_grid = seq(0.1, 0.9, by = 0.1),
                              criterion = c("bic", "aic"), seed = 1) {
  fdr_method <- match.arg(fdr_method)
  preselection <- match.arg(preselection)
  knockoff_method <- match.arg(knockoff_method)
  aggregation <- match.arg(aggregation)
  penalty <- match.arg(penalty)
  criterion <- match.arg(criterion)
  X <- as.matrix(X)
  validate_survival_inputs(X, time, status)
  feature_names <- colnames(X)
  if (is.null(feature_names)) feature_names <- make_names("feature_", ncol(X))

  start <- Sys.time()
  screening <- if (preselection == "BH") {
    cox_bh(X, time, status, X_cov, fdr_pre)
  } else {
    cox_by(X, time, status, X_cov, fdr_pre)
  }
  screened_index <- screening$selected
  if (length(screened_index) < 2) {
    stop("Fewer than two features passed preselection. Increase fdr_pre or check the input data.", call. = FALSE)
  }
  X_screened <- X[, screened_index, drop = FALSE]

  result <- switch(
    fdr_method,
    ko = ko_fdr(
      X_screened, time, status, X_cov, fdr_target, knockoff_method, corr_max,
      offset, penalty, alpha_grid, criterion, seed
    ),
    mko = mko_fdr(
      X_screened, time, status, X_cov, M, fdr_target, knockoff_method, corr_max,
      offset, penalty, alpha_grid, criterion, seed
    ),
    ds = ds_fdr(
      X_screened, time, status, X_cov, fdr_target, prop, aggregation, offset,
      penalty, alpha_grid, criterion, seed
    ),
    mds = mds_fdr(
      X_screened, time, status, X_cov, M, fdr_target, prop, aggregation, offset,
      penalty, alpha_grid, criterion, seed
    )
  )
  result$method <- fdr_method
  result$screened_index <- screened_index
  result$selected_index <- screened_index[result$selected]
  result$selected_features <- feature_names[result$selected_index]
  result$elapsed_minutes <- as.numeric(difftime(Sys.time(), start, units = "mins"))
  result
}
