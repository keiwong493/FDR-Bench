source(file.path("R", "load_all.R"))

#' Run one replicate from the article's 36-scenario simulation design.
#'
#' @param empirical_covariance Square covariance matrix derived from reference proteomics data.
#' @param scenario Row number from `article_scenarios()`.
#' @param replicate Integer seed identifying the Monte Carlo replicate.
#' @param methods FDR methods to compare, usually `mko` and `mds`.
#' @param M Number of repeated knockoffs or data splits for MKO/MDS.
run_article_scenario <- function(empirical_covariance, scenario = 1, replicate = 1,
                                 methods = c("mko", "mds"), M = 10) {
  scenarios <- article_scenarios()
  if (scenario < 1 || scenario > nrow(scenarios)) {
    stop("scenario must index one row of article_scenarios().", call. = FALSE)
  }
  setting <- scenarios[scenario, ]
  simulated_data <- simulate_survival_data(
    empirical_covariance = empirical_covariance,
    n = 20000,
    p = 500,
    signal_proportion = 0.05,
    signal_variance = setting$signal_variance,
    censoring_rate = setting$censoring_rate,
    beta_distribution = setting$beta_distribution,
    survival_distribution = setting$survival_distribution,
    kappa = setting$kappa,
    seed = replicate
  )
  results <- run_simulation_replicate(
    simulated_data = simulated_data,
    methods = methods,
    penalties = c("lasso", "enet", "mcp", "scad", "alasso", "aenet"),
    M = M,
    fdr_target = 0.1,
    fdr_pre = 0.2,
    knockoff_method = "Model-X",
    prop = 0.8,
    aggregation = "times",
    offset = 0,
    criterion = "bic",
    seed = replicate
  )
  cbind(data.frame(scenario = scenario, replicate = replicate, setting), results)
}
