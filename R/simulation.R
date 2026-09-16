r_laplace <- function(n, location = 0, scale = 1) {
  uniform <- stats::runif(n, -0.5, 0.5)
  location - scale * sign(uniform) * log(1 - 2 * abs(uniform))
}

#' Simulate a standardized protein matrix using an empirical covariance structure.
#'
#' @param empirical_covariance Square protein covariance matrix from a reference dataset.
#' @param n Number of simulated participants.
#' @param p Number of proteins sampled from the covariance matrix.
#' @param seed Random seed for protein selection and multivariate sampling.
draw_proteomics_matrix <- function(empirical_covariance, n, p, seed = 1) {
  covariance <- as.matrix(empirical_covariance)
  if (nrow(covariance) != ncol(covariance) || nrow(covariance) < p) {
    stop("empirical_covariance must be square and have at least p rows and columns.", call. = FALSE)
  }
  set.seed(seed)
  index <- sample.int(nrow(covariance), p)
  X <- MASS::mvrnorm(n, mu = rep(0, p), Sigma = covariance[index, index, drop = FALSE])
  X <- scale(X)
  colnames(X) <- paste0("Protein", seq_len(p))
  X
}

#' Generate sparse Gaussian or Laplace protein effects.
#'
#' @param p Number of proteins.
#' @param signal_proportion Fraction of proteins with nonzero effects.
#' @param signal_variance Target variance explained by the protein linear predictor.
#' @param distribution Distribution of nonzero effects: `gaussian` or `laplace`.
#' @param seed Random seed for selecting causal proteins and sampling effects.
draw_effects <- function(p, signal_proportion, signal_variance,
                         distribution = c("gaussian", "laplace"), seed = 1) {
  distribution <- match.arg(distribution)
  signal_count <- round(p * signal_proportion)
  beta <- numeric(p)
  if (signal_count == 0) return(beta)
  set.seed(seed)
  signal_index <- sample.int(p, signal_count)
  if (distribution == "gaussian") {
    beta[signal_index] <- stats::rnorm(signal_count, sd = sqrt(signal_variance / signal_count))
  } else {
    beta[signal_index] <- r_laplace(signal_count, scale = sqrt(signal_variance / (2 * signal_count)))
  }
  beta
}

generate_event_time <- function(X, beta, signal_variance,
                                distribution = c("weibull", "expgamma"),
                                kappa = 0, location = 0) {
  distribution <- match.arg(distribution)
  linear_predictor <- as.vector(X %*% beta)
  predictor_variance <- stats::var(linear_predictor)
  if (distribution == "weibull") {
    error_variance <- pi^2 / 6
    error_scale <- sqrt((1 / signal_variance - 1) * predictor_variance / error_variance)
    error <- -log(-log(stats::runif(nrow(X))))
    return(exp(location + linear_predictor + error_scale * (error + kappa)))
  }
  error_variance <- trigamma(kappa)
  error_scale <- sqrt((1 / signal_variance - 1) * predictor_variance / error_variance)
  error <- log(stats::rgamma(nrow(X), shape = kappa, scale = 1)) - digamma(kappa)
  exp(location + linear_predictor + error_scale * error)
}

apply_random_censoring <- function(event_time, censoring_rate, seed = 1) {
  if (censoring_rate < 0 || censoring_rate >= 1) {
    stop("censoring_rate must be in [0, 1).", call. = FALSE)
  }
  set.seed(seed)
  n <- length(event_time)
  censored <- sample.int(n, round(n * censoring_rate))
  observed_time <- event_time
  observed_time[censored] <- event_time[censored] * stats::runif(length(censored))
  list(time = observed_time, status = as.integer(!(seq_len(n) %in% censored)))
}

#' Simulate proteomics survival data using the article's generative framework.
#'
#' @param empirical_covariance Square reference covariance matrix for protein correlation.
#' @param n Number of simulated participants.
#' @param p Number of simulated proteins.
#' @param signal_proportion Fraction of proteins with nonzero effects.
#' @param signal_variance Target variance explained by the protein linear predictor.
#' @param censoring_rate Target fraction of participants randomly censored.
#' @param beta_distribution Nonzero-effect distribution: `gaussian` or `laplace`.
#' @param survival_distribution Event-time distribution: `weibull` or `expgamma`.
#' @param kappa ExpGamma shape parameter; use zero for Weibull scenarios.
#' @param location Location parameter on the log event-time scale.
#' @param seed Random seed for all simulation steps.
simulate_survival_data <- function(empirical_covariance, n = 20000, p = 500,
                                   signal_proportion = 0.05, signal_variance = 0.8,
                                   censoring_rate = 0.7,
                                   beta_distribution = c("gaussian", "laplace"),
                                   survival_distribution = c("weibull", "expgamma"),
                                   kappa = 0.8, location = 0, seed = 1) {
  beta_distribution <- match.arg(beta_distribution)
  survival_distribution <- match.arg(survival_distribution)
  X <- draw_proteomics_matrix(empirical_covariance, n, p, seed)
  beta <- draw_effects(p, signal_proportion, signal_variance, beta_distribution, seed)
  event_time <- generate_event_time(
    X, beta, signal_variance, survival_distribution, kappa, location
  )
  observed <- apply_random_censoring(event_time, censoring_rate, seed)
  list(
    X = X,
    time = observed$time,
    status = observed$status,
    true_index = which(beta != 0),
    true_features = colnames(X)[beta != 0],
    beta = beta,
    parameters = list(
      n = n, p = p, signal_proportion = signal_proportion,
      signal_variance = signal_variance, censoring_rate = censoring_rate,
      beta_distribution = beta_distribution,
      survival_distribution = survival_distribution, kappa = kappa,
      actual_censoring_rate = mean(observed$status == 0)
    )
  )
}

article_scenarios <- function() {
  grid <- expand.grid(
    signal_variance = c(0.6, 0.8),
    censoring_rate = c(0.70, 0.90, 0.95),
    beta_distribution = c("gaussian", "laplace"),
    survival_distribution = c("weibull", "expgamma"),
    kappa = c(0.8, 1.2),
    stringsAsFactors = FALSE
  )
  grid$kappa[grid$survival_distribution == "weibull"] <- 0
  unique(grid)
}

selection_accuracy <- function(selected_index, true_index) {
  selected_index <- as.integer(selected_index)
  if (length(selected_index) == 0) return(data.frame(FDR = 0, Power = 0, Selected = 0))
  true_discoveries <- sum(selected_index %in% true_index)
  data.frame(
    FDR = (length(selected_index) - true_discoveries) / length(selected_index),
    Power = true_discoveries / length(true_index),
    Selected = length(selected_index)
  )
}

#' Benchmark FDR-method and Cox-penalty combinations on one simulated dataset.
#'
#' @param simulated_data Output from `simulate_survival_data()`.
#' @param methods FDR methods to compare, chosen from `ko`, `mko`, `ds`, and `mds`.
#' @param penalties Penalized Cox learners to compare.
#' @param M Number of repeated knockoffs or data splits for MKO/MDS.
#' @param fdr_target Final multivariable FDR target.
#' @param fdr_pre BH/BY prescreening FDR target.
#' @param knockoff_method Knockoff generator for KO/MKO analyses.
#' @param prop Screening-split fraction for DS/MDS analyses.
#' @param aggregation Mirror-statistic function for DS/MDS analyses.
#' @param offset Adaptive-threshold offset of zero or one.
#' @param criterion Information criterion for Cox-penalty tuning.
#' @param seed Random seed shared across compared analyses.
run_simulation_replicate <- function(simulated_data, methods = c("mko", "mds"),
                                     penalties = c("lasso", "enet", "mcp", "scad", "alasso", "aenet"),
                                     M = 10, fdr_target = 0.1, fdr_pre = 0.2,
                                     knockoff_method = "Model-X", prop = 0.8,
                                     aggregation = "times", offset = 0,
                                     criterion = "bic", seed = 1) {
  combinations <- expand.grid(method = methods, penalty = penalties, stringsAsFactors = FALSE)
  results <- lapply(seq_len(nrow(combinations)), function(index) {
    setting <- combinations[index, ]
    selection <- tryCatch(
      run_fdr_selection(
        X = simulated_data$X, time = simulated_data$time, status = simulated_data$status,
        M = M, fdr_target = fdr_target, fdr_method = setting$method,
        fdr_pre = fdr_pre, knockoff_method = knockoff_method, prop = prop,
        aggregation = aggregation, offset = offset, penalty = setting$penalty,
        criterion = criterion, seed = seed
      ),
      error = function(error) error
    )
    if (inherits(selection, "error")) {
      return(data.frame(
        method = setting$method, penalty = setting$penalty,
        FDR = NA_real_, Power = NA_real_, Selected = NA_integer_,
        Runtime_min = NA_real_, Error = conditionMessage(selection)
      ))
    }
    accuracy <- selection_accuracy(selection$selected_index, simulated_data$true_index)
    cbind(
      data.frame(method = setting$method, penalty = setting$penalty), accuracy,
      Runtime_min = selection$elapsed_minutes, Error = NA_character_
    )
  })
  do.call(rbind, results)
}
