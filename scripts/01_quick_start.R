source(file.path("R", "load_all.R"))

p <- 40
empirical_covariance <- 0.35 ^ abs(outer(seq_len(p), seq_len(p), "-"))
simulated_data <- simulate_survival_data(
  empirical_covariance = empirical_covariance,
  n = 500,
  p = p,
  signal_proportion = 0.15,
  signal_variance = 0.8,
  censoring_rate = 0.3,
  beta_distribution = "laplace",
  survival_distribution = "expgamma",
  kappa = 0.8,
  seed = 2026
)

methods <- c("ko", "mko", "ds", "mds")
results <- lapply(methods, function(method) {
  run_fdr_selection(
    X = simulated_data$X,
    time = simulated_data$time,
    status = simulated_data$status,
    fdr_method = method,
    M = 3,
    fdr_target = 0.1,
    fdr_pre = 0.2,
    knockoff_method = "Model-X",
    prop = 0.8,
    aggregation = "times",
    offset = 0,
    penalty = "alasso",
    criterion = "bic",
    seed = 2026
  )
})
names(results) <- toupper(methods)

summary <- do.call(rbind, lapply(names(results), function(method) {
  selection <- results[[method]]
  accuracy <- selection_accuracy(selection$selected_index, simulated_data$true_index)
  cbind(data.frame(Method = method), accuracy, Runtime_min = selection$elapsed_minutes)
}))

print(summary)
lapply(results, function(selection) selection$selected_features)
