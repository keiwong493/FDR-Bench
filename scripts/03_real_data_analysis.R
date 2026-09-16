source(file.path("R", "load_all.R"))

#' Apply the article's panel-selection and prediction workflow to one outcome.
#'
#' @param proteomics Numeric matrix of standardized protein abundances.
#' @param time Positive observed follow-up times.
#' @param status Event indicators coded as one for events and zero for censoring.
#' @param covariates Optional adjustment-covariate matrix.
#' @param seed Base random seed for splits and FDR methods.
run_article_real_data_analysis <- function(proteomics, time, status, covariates = NULL,
                                           seed = 1) {
  run_real_data_benchmark(
    X = proteomics,
    time = time,
    status = status,
    X_cov = covariates,
    methods = c("mko", "mds"),
    selection_fraction = 2 / 3,
    training_fraction = 2 / 3,
    M = 10,
    fdr_target = 0.1,
    fdr_pre = 0.2,
    penalty = "alasso",
    seed = seed
  )
}
