# FDR Bench: FDR Controlled Variable Selection for Proteomics Survival Analysis

## Overview

FDR Bench is an R implementation for benchmarking false discovery rate (FDR) controlled variable selection in high dimensional proteomics survival analysis.

The workflow first screens proteins using marginal Cox regression with BH or BY adjustment, then applies knockoff (KO), multiple knockoff (MKO), data splitting (DS), or multiple data splitting (MDS) for multivariable selection. Each method supports Lasso, elastic net, adaptive Lasso, adaptive elastic net, MCP, and SCAD penalties. The repository also provides functions for simulating correlated proteomics data, comparing selection performance, and evaluating selected protein panels with Cox prediction models.

![FDR Bench study design](figures/Figure1.png)

## Repo Contents

1. `R/00_packages.R` checks and loads the required R packages.
2. `R/fdr_methods.R` provides marginal Cox screening, knockoff generation, penalized Cox models, and the four FDR selection methods.
3. `R/simulation.R` generates correlated protein matrices, sparse effects, and censored survival outcomes, and evaluates selection performance.
4. `R/evaluation.R` compares selected protein panels with BH, BY, Lasso, and all protein baselines using separate training and test data.
5. `R/load_all.R` loads the complete implementation from the repository root.
6. `scripts/01_quick_start.R` generates example data and runs all four FDR methods.
7. `scripts/02_article_simulation.R` runs a simulation replicate from a predefined scenario grid.
8. `scripts/03_real_data_analysis.R` provides a wrapper for protein selection and prediction evaluation for one survival outcome.
9. `figures/Figure1.png` is the study design schematic.

## Installation

Install the required R packages:

```r
install.packages(c(
  "MASS", "Matrix", "mvtnorm", "survival", "ncvreg", "glmnet", "knockoff"
))
```

Clone the repository, change into the repository root, and load the implementation:

```r
source("R/load_all.R")
```

## Workflow

### Step 1: Prepare the inputs

The selection functions use a protein matrix and a survival outcome aligned by participant:

1. `X`: Numeric matrix with participants in rows and proteins in columns. Values must be finite. Column names identify the proteins in the output.
2. `time`: Numeric vector of positive, finite observed follow up times, with one value per row of `X`.
3. `status`: Event indicator vector, with `1` for an event and `0` for censoring.
4. `X_cov`: Optional numeric covariate matrix with the same rows as `X`. Categorical covariates should be encoded as numeric indicator columns. Use `NULL` for no adjustment covariates.

Use the same participant order in all inputs. Covariates are included in marginal Cox screening and retained without penalization in the multivariable selection models.

### Step 2: Select proteins with one of four FDR methods

`run_fdr_selection()` performs marginal Cox screening followed by the method selected through `fdr_method`. Proteins enter the multivariable analysis when their adjusted screening p values are below `fdr_pre`. At least two proteins must pass this screening step.

**KO** fits a penalized Cox model to the original proteins and their knockoff copies. It calculates the difference between their absolute coefficients and selects proteins using an adaptive threshold.

```r
ko <- run_fdr_selection(
  X = X, time = time, status = status,
  fdr_method = "ko",
  knockoff_method = "Model-X",
  fdr_target = 0.05,
  penalty = "lasso"
)
```

**MKO** performs repeated knockoff analyses and combines their selections through normalized inclusion rates. Each selected protein receives a weight equal to the reciprocal of the number selected in that run; these weights are averaged across runs before aggregation.

```r
mko <- run_fdr_selection(
  X = X, time = time, status = status,
  fdr_method = "mko",
  M = 10,
  knockoff_method = "Model-X",
  fdr_target = 0.05,
  penalty = "lasso"
)
```

**DS** partitions participants into two subsets, stratified by event status. It screens proteins using penalized Cox regression on the first subset and estimates their coefficients using unpenalized Cox regression on the second. The paired coefficients form mirror statistics for adaptive thresholding.

```r
ds <- run_fdr_selection(
  X = X, time = time, status = status,
  fdr_method = "ds",
  prop = 2 / 3,
  aggregation = "times",
  fdr_target = 0.05,
  penalty = "lasso"
)
```

**MDS** repeats the DS procedure with different random partitions and aggregates selections using normalized inclusion rates.

```r
mds <- run_fdr_selection(
  X = X, time = time, status = status,
  fdr_method = "mds",
  M = 10,
  prop = 2 / 3,
  aggregation = "times",
  fdr_target = 0.05,
  penalty = "lasso"
)
```

The examples use the same interface. Supply `X_cov = covariates` to include adjustment covariates, and use the following arguments to configure the analysis.

**Shared arguments**

1. `fdr_method`: Selection method, chosen from `"ko"`, `"mko"`, `"ds"`, and `"mds"`.
2. `fdr_target`: Nominal FDR target, strictly between `0` and `1`. For MKO and MDS, it is used for each run and for the final inclusion rate aggregation.
3. `preselection`: Adjustment of marginal Cox p values, either `"BH"` for Benjamini–Hochberg or `"BY"` for Benjamini–Yekutieli.
4. `fdr_pre`: Adjusted p value cutoff for marginal screening, between `0` and `1`.
5. `penalty`: Cox penalty, chosen from `"lasso"` (Lasso), `"enet"` (elastic net), `"alasso"` (adaptive Lasso), `"aenet"` (adaptive elastic net), `"mcp"` (minimax concave penalty), and `"scad"` (smoothly clipped absolute deviation).
6. `criterion`: Information criterion for selecting the regularization level, either `"bic"` or `"aic"`.
7. `alpha_grid`: Numeric vector of candidate mixing values for elastic net and adaptive elastic net. Values range from `0` for ridge to `1` for Lasso. Other penalties do not use this argument.
8. `offset`: Value added to the numerator of the estimated false discovery proportion during thresholding. Choose `0` for no addition or `1` for a more conservative threshold.
9. `seed`: Integer random seed controlling knockoff generation or data partitioning.
10. `M`: Positive integer giving the number of knockoff analyses for MKO or data splits for MDS. KO and DS do not use this argument.

**KO and MKO arguments**

1. `knockoff_method`: Knockoff construction, chosen from `"Model-X"`, `"Fixed-X"`, and `"SCIT"`. These call the second order, fixed design, and local SCIT generators, respectively.
2. `corr_max`: Correlation threshold used to form clusters in the SCIT construction. Other knockoff generators do not use this argument.

**DS and MDS arguments**

1. `prop`: Fraction of participants assigned to the penalized Cox screening subset, strictly between `0` and `1`. Sampling is performed separately within the event and censored groups; the remainder forms the estimation subset.
2. `aggregation`: Mirror statistic construction. `"times"` uses the product of the coefficient magnitudes, `"min"` uses twice their minimum, and `"plus"` uses their sum. Each magnitude is multiplied by the sign of the product of the two coefficients.

The underlying functions `ko_fdr()`, `mko_fdr()`, `ds_fdr()`, and `mds_fdr()` apply the corresponding method directly to the supplied protein matrix without marginal BH or BY screening.

### Step 3: Inspect the selection results

`run_fdr_selection()` returns a list containing the selected proteins and method specific statistics:

```r
mds$selected_features
mds$selected_index
mds$inclusion_rate
```

1. `selected_features`: Names of selected proteins. Generated names are used when `X` has no column names.
2. `selected_index`: Column indices of selected proteins in the original `X` matrix.
3. `screened_index`: Column indices in `X` that passed marginal screening.
4. `selected`: Selected column indices within the screened matrix.
5. `W`: Signed feature statistics for the screened proteins. KO and DS return a vector; MKO and MDS return a matrix with repetitions in rows and proteins in columns.
6. `threshold`: Adaptive selection threshold for KO and DS.
7. `inclusion_rate`: Normalized inclusion rates for MKO and MDS, in the order of `screened_index`.
8. `method`: Method code used for selection.
9. `elapsed_minutes`: Elapsed time for marginal screening and multivariable selection.

### Step 4: Compare methods with simulated data

`simulate_survival_data()` generates a correlated protein matrix, sparse effects, and a censored survival outcome from a supplied reference covariance matrix.

```r
simulated_data <- simulate_survival_data(
  empirical_covariance = empirical_covariance,
  n = 500,
  p = 40,
  signal_proportion = 0.15,
  signal_variance = 0.8,
  censoring_rate = 0.3,
  beta_distribution = "laplace",
  survival_distribution = "expgamma",
  kappa = 0.8,
  seed = 2026
)
```

1. `empirical_covariance`: Square reference covariance matrix describing protein dependence, with at least `p` rows and columns.
2. `n` and `p`: Numbers of simulated participants and proteins.
3. `signal_proportion`: Fraction of proteins assigned nonzero effects.
4. `signal_variance`: Target fraction of variance attributable to the protein linear predictor on the log survival time scale, strictly between `0` and `1`.
5. `censoring_rate`: Fraction of participants randomly assigned censoring, from `0` up to but not including `1`.
6. `beta_distribution`: Distribution of nonzero effects, either `"gaussian"` or `"laplace"`.
7. `survival_distribution`: Survival generator, either `"weibull"` or `"expgamma"`.
8. `kappa`: Positive Gamma shape parameter for `"expgamma"`; use `0` for the Weibull generator.
9. `location`: Location parameter on the log survival time scale.
10. `seed`: Integer random seed for simulation.

The function returns `X`, `time`, `status`, nonzero effect indices in `true_index`, protein names in `true_features`, the coefficient vector `beta`, and the simulation settings in `parameters`.

`run_simulation_replicate()` applies combinations of FDR methods and Cox penalties to one simulated dataset:

```r
comparison <- run_simulation_replicate(
  simulated_data = simulated_data,
  methods = c("ko", "mko", "ds", "mds"),
  penalties = c("lasso", "alasso"),
  M = 3,
  seed = 2026
)

comparison
```

`simulated_data` is the output of `simulate_survival_data()`. `methods` and `penalties` specify the combinations to compare. The remaining arguments, `M`, `fdr_target`, `fdr_pre`, `knockoff_method`, `prop`, `aggregation`, `offset`, `criterion`, and `seed`, configure selection as described above.

The returned data frame contains `method`, `penalty`, `FDR`, `Power`, `Selected`, `Runtime_min`, and `Error`. For a single replicate, `FDR` records the false discovery proportion; its average across replicates estimates FDR. `Power` is the proportion of true signals selected. Failed combinations retain an error message and missing performance values.

`article_scenarios()` lists predefined combinations of simulation settings. `run_article_scenario()` in `scripts/02_article_simulation.R` runs a row from this grid, with `scenario` identifying the row and `replicate` setting the simulation seed.

### Step 5: Evaluate protein panels in survival prediction

`run_real_data_benchmark()` partitions participants into selection, training, and test subsets, stratified by event status. It selects proteins on the selection subset, fits Cox prediction models on the training subset, and evaluates them on the test subset. The comparison includes the requested FDR methods, marginal BH and BY selection, Lasso tuned by BIC, and all proteins.

```r
real_result <- run_real_data_benchmark(
  X = X,
  time = time,
  status = status,
  methods = c("mko", "mds"),
  seed = 1
)

real_result$MDS$selection$selected_features
real_result$MDS$evaluation
```

1. `X`, `time`, and `status`: Protein matrix and survival outcome as described in Step 1.
2. `X_cov`: Optional covariates used for FDR selection and marginal BH/BY selection. Prediction models use the selected proteins.
3. `methods`: Character vector of FDR methods to compare, chosen from `"ko"`, `"mko"`, `"ds"`, and `"mds"`.
4. `selection_fraction`: Fraction of all participants reserved for feature selection, strictly between `0` and `1`.
5. `training_fraction`: Fraction of the remaining participants used for prediction model training, strictly between `0` and `1`. The rest form the test subset.
6. `M`, `fdr_target`, `fdr_pre`, and `penalty`: Repetition count, final FDR target, marginal screening cutoff, and Cox penalty for FDR selection.
7. `seed`: Integer random seed for participant partitions and stochastic selection.

The result is a named list with one entry per method. Each FDR entry contains `selection` and `evaluation`; baseline entries contain `selected_index` and `evaluation`. Evaluation fields include the number selected, concordance index, its confidence interval, and `RMSE`. The latter compares scaled observed times with inverted scaled Cox risk scores, using min max scaling for both quantities.

For existing training and test datasets, `evaluate_cox_panel()` accepts `selected_index`, `X_train`, `time_train`, `status_train`, `X_test`, `time_test`, and `status_test`. Protein columns must match between `X_train` and `X_test`.

## Example Data

`scripts/01_quick_start.R` generates synthetic protein and survival data, runs all four FDR methods, and prints their selection performance. It requires no external data files.

```r
source("scripts/01_quick_start.R")

results$MDS$selected_features
summary
```

The same example can be run from a terminal:

```bash
Rscript scripts/01_quick_start.R
```

Sourcing the script also creates `empirical_covariance` and `simulated_data`, which can be reused in the simulation examples. To try the selection or prediction examples with these data, define:

```r
X <- simulated_data$X
time <- simulated_data$time
status <- simulated_data$status
```

## Dependencies

The implementation has been run with R 4.4.1 and uses `MASS`, `Matrix`, `mvtnorm`, `survival`, `ncvreg`, `glmnet`, and `knockoff`. Sourcing `R/load_all.R` checks and loads these packages before loading the functions.

## Data Availability

UK Biobank Pharma Proteomics Project participant level data and derived inputs are not included. Access and preprocessing must comply with the relevant UK Biobank data access terms.

## Citation

Please cite the accompanying manuscript when using this code:

Wang, Q. and Wang, Y. *A Comprehensive Comparison on FDR Control Variable Selection Methods for Proteomics Survival Data Analysis*. Manuscript in preparation.
