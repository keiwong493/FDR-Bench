stratified_partition <- function(status, proportion, seed = 1) {
  if (!is.numeric(proportion) || length(proportion) != 1 || proportion <= 0 || proportion >= 1) {
    stop("proportion must be strictly between 0 and 1.", call. = FALSE)
  }
  set.seed(seed)
  sample_group <- function(index) {
    if (length(index) < 2) return(index)
    sample(index, floor(proportion * length(index)), replace = FALSE)
  }
  first <- sort(c(sample_group(which(status == 1)), sample_group(which(status == 0))))
  list(first = first, second = setdiff(seq_along(status), first))
}

risk_score_rmse <- function(risk_score, observed_time) {
  if (diff(range(risk_score)) == 0 || diff(range(observed_time)) == 0) return(NA_real_)
  scaled_time <- (observed_time - min(observed_time)) / diff(range(observed_time))
  scaled_risk <- (risk_score - min(risk_score)) / diff(range(risk_score))
  sqrt(mean((scaled_time - (1 - scaled_risk))^2, na.rm = TRUE))
}

#' Evaluate a selected protein panel using a Cox model on held-out participants.
#'
#' @param selected_index Column indices of selected proteins in `X_train` and `X_test`.
#' @param X_train Training-set protein matrix.
#' @param time_train Training-set observed follow-up times.
#' @param status_train Training-set event indicators coded as one or zero.
#' @param X_test Test-set protein matrix.
#' @param time_test Test-set observed follow-up times.
#' @param status_test Test-set event indicators coded as one or zero.
evaluate_cox_panel <- function(selected_index, X_train, time_train, status_train,
                               X_test, time_test, status_test) {
  if (length(selected_index) == 0) {
    return(list(Selected = 0L, C_index = 0.5, CI_lower = NA_real_, CI_upper = NA_real_, RMSE = NA_real_))
  }
  X_train <- as.matrix(X_train)
  X_test <- as.matrix(X_test)
  selected_index <- sort(unique(selected_index))
  variable_names <- paste0("V", selected_index)
  train_data <- data.frame(
    time = time_train, status = status_train,
    stats::setNames(as.data.frame(X_train[, selected_index, drop = FALSE]), variable_names),
    check.names = FALSE
  )
  test_data <- data.frame(
    time = time_test, status = status_test,
    stats::setNames(as.data.frame(X_test[, selected_index, drop = FALSE]), variable_names),
    check.names = FALSE
  )
  formula <- stats::as.formula(
    paste("survival::Surv(time, status) ~", paste(variable_names, collapse = " + "))
  )
  fit <- tryCatch(survival::coxph(formula, data = train_data), error = function(error) NULL)
  if (is.null(fit)) {
    return(list(Selected = length(selected_index), C_index = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_, RMSE = NA_real_))
  }
  risk_score <- tryCatch(stats::predict(fit, newdata = test_data, type = "lp"), error = function(error) NULL)
  if (is.null(risk_score) || any(!is.finite(risk_score))) {
    return(list(Selected = length(selected_index), C_index = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_, RMSE = NA_real_))
  }
  concordance <- survival::concordance(survival::Surv(time_test, status_test) ~ I(-risk_score))
  standard_error <- sqrt(concordance$var)
  list(
    Selected = length(selected_index),
    C_index = concordance$concordance,
    CI_lower = concordance$concordance - 1.96 * standard_error,
    CI_upper = concordance$concordance + 1.96 * standard_error,
    RMSE = risk_score_rmse(risk_score, time_test)
  )
}

lasso_bic_selection <- function(X, time, status) {
  fit <- glmnet::glmnet(as.matrix(X), survival::Surv(time, status), family = "cox", alpha = 1)
  bic <- information_criterion(glmnet_cox_loss(fit), fit$df, nrow(X), "bic")
  coefficients <- as.numeric(stats::coef(fit, s = fit$lambda[which.min(bic)]))
  which(coefficients != 0)
}

#' Compare FDR-selected panels with BH, BY, Lasso, and all-protein baselines.
#'
#' @param X Numeric protein matrix with participants in rows and proteins in columns.
#' @param time Positive observed follow-up times.
#' @param status Event indicators coded as one for events and zero for censoring.
#' @param X_cov Optional adjustment-covariate matrix passed to the FDR selection step.
#' @param methods FDR methods to compare, usually `mko` and `mds`.
#' @param selection_fraction Fraction of observations reserved for feature selection.
#' @param training_fraction Fraction of remaining observations used to fit prediction models.
#' @param M Number of repeated knockoffs or data splits for MKO/MDS.
#' @param fdr_target Final multivariable FDR target.
#' @param fdr_pre BH prescreening FDR target.
#' @param penalty Penalized Cox learner used in FDR selection.
#' @param seed Base random seed for stratified splits and stochastic selection.
run_real_data_benchmark <- function(X, time, status, X_cov = NULL,
                                    methods = c("mko", "mds"),
                                    selection_fraction = 2 / 3,
                                    training_fraction = 2 / 3,
                                    M = 10, fdr_target = 0.1,
                                    fdr_pre = 0.2, penalty = "alasso",
                                    seed = 1) {
  X <- as.matrix(X)
  validate_survival_inputs(X, time, status)
  selection_split <- stratified_partition(status, selection_fraction, seed)
  prediction_split <- stratified_partition(status[selection_split$second], training_fraction, seed + 1)
  train_index <- selection_split$second[prediction_split$first]
  test_index <- selection_split$second[prediction_split$second]
  selection_index <- selection_split$first

  evaluate_selection <- function(selected_index) {
    evaluate_cox_panel(
      selected_index,
      X[train_index, , drop = FALSE], time[train_index], status[train_index],
      X[test_index, , drop = FALSE], time[test_index], status[test_index]
    )
  }

  fdr_results <- lapply(methods, function(method) {
    selection <- run_fdr_selection(
      X = X[selection_index, , drop = FALSE], time = time[selection_index],
      status = status[selection_index], X_cov = if (is.null(X_cov)) NULL else X_cov[selection_index, , drop = FALSE],
      M = M, fdr_target = fdr_target, fdr_method = method, fdr_pre = fdr_pre,
      knockoff_method = "Model-X", prop = 0.8,
      aggregation = if (method == "mds") "plus" else "times",
      offset = 0, penalty = penalty, criterion = "bic", seed = seed
    )
    list(selection = selection, evaluation = evaluate_selection(selection$selected_index))
  })
  names(fdr_results) <- toupper(methods)

  bh <- cox_bh(X[selection_index, , drop = FALSE], time[selection_index], status[selection_index],
               if (is.null(X_cov)) NULL else X_cov[selection_index, , drop = FALSE], fdr_target)
  by <- cox_by(X[selection_index, , drop = FALSE], time[selection_index], status[selection_index],
               if (is.null(X_cov)) NULL else X_cov[selection_index, , drop = FALSE], fdr_target)
  lasso <- lasso_bic_selection(X[selection_index, , drop = FALSE], time[selection_index], status[selection_index])

  c(
    fdr_results,
    list(
      BH = list(selected_index = bh$selected, evaluation = evaluate_selection(bh$selected)),
      BY = list(selected_index = by$selected, evaluation = evaluate_selection(by$selected)),
      Lasso = list(selected_index = lasso, evaluation = evaluate_selection(lasso)),
      All = list(selected_index = seq_len(ncol(X)), evaluation = evaluate_selection(seq_len(ncol(X))))
    )
  )
}
