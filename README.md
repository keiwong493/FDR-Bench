# FDR Bench: FDR Controlled Variable Selection for Proteomics Survival Analysis

## Overview

FDR Bench is an R implementation for benchmarking false discovery rate (FDR) controlled variable selection in high dimensional proteomics survival analysis.

The study compares four frameworks: knockoff (KO), multiple knockoff (MKO), data splitting (DS), and multiple data splitting (MDS). Each is combined with six penalized Cox regression learners: Lasso, elastic net, adaptive Lasso, adaptive elastic net, MCP, and SCAD. Simulations preserve realistic protein correlation by sampling from an empirical UK Biobank Pharma Proteomics Project covariance structure. Performance is assessed using empirical FDR, statistical power, and runtime across 36 survival data scenarios.

![FDR Bench study design](figures/Figure1.png)

## Repo Contents

1. `R/00_packages.R` checks and loads the required R packages.
2. `R/fdr_methods.R` provides BH/BY prescreening plus KO, MKO, DS, and MDS selection. All principal function arguments have `@param` documentation in the code.
3. `R/simulation.R` provides protein covariance sampling, sparse effect generation, survival time generation, censoring, and the article's 36 scenario grid.
4. `R/evaluation.R` evaluates selected panels in train and test survival prediction and provides BH, BY, Lasso, and all protein baselines.
5. `R/load_all.R` loads the complete implementation from the repository root.
6. `scripts/01_quick_start.R` is a fully reproducible simulated example for all four FDR methods.
7. `scripts/02_article_simulation.R` runs one replicate of a main article simulation scenario.
8. `scripts/03_real_data_analysis.R` is a template function for one real proteomics survival outcome.
9. `figures/Figure1.png` is the study design schematic.

## Workflow

1. Prepare a numeric protein matrix `X`, observed follow up time `time`, and event indicator `status`.
2. Use marginal Cox BH or BY adjustment to prescreen proteins at `fdr_pre`.
3. Apply KO, MKO, DS, or MDS to the prescreened proteins at `fdr_target`.
4. For simulations, repeat this analysis across the article's scenario grid and evaluate empirical FDR and power.
5. For real data, keep feature selection separate from train/test prediction evaluation.

## Installation

FDR Bench requires R 4.4 or later. Install the dependencies once:

```r
install.packages(c(
  "MASS", "Matrix", "mvtnorm", "survival", "ncvreg", "glmnet", "knockoff"
))
```

Clone the repository, change into the repository root, and load the implementation:

```r
source("R/load_all.R")
```

## Example Data

The repository does not include restricted UK Biobank data. `scripts/01_quick_start.R` instead creates a small correlated protein matrix and a censored survival outcome, allowing the entire workflow to run without external files:

```r
source("scripts/01_quick_start.R")
```

or

```bash
Rscript scripts/01_quick_start.R
```

The script returns one selection object for each of KO, MKO, DS, and MDS, together with empirical FDR, power, number selected, and runtime.

## Quick Start

Given a protein matrix `X`, follow up times `time`, and event indicators `status`, run the shared selection interface:

```r
result <- run_fdr_selection(
  X = X,
  time = time,
  status = status,
  fdr_method = "mds",
  M = 10,
  fdr_target = 0.10,
  preselection = "BH",
  fdr_pre = 0.20,
  prop = 0.80,
  aggregation = "times",
  offset = 0,
  penalty = "alasso",
  criterion = "bic",
  seed = 2026
)

result$selected_features
```

`X_cov` may be supplied as an optional adjustment covariate matrix. Its columns are included in Cox models without penalization.

## Main Function Inputs

### `run_fdr_selection()`

**`X`** is a numeric `n × p` protein matrix. Participants are rows and proteins are columns. Protein names are retained in `selected_features`.

**`time`** is the positive observed follow up time for each participant. **`status`** is the event indicator, with `1` for an event and `0` for censoring.

**`X_cov`** is an optional numeric adjustment covariate matrix. **`fdr_method`** selects `"ko"`, `"mko"`, `"ds"`, or `"mds"`.

**`fdr_target`** is the nominal final FDR level, set to `0.10` in the article. **`preselection`** selects marginal `"BH"` or `"BY"` adjustment, while **`fdr_pre`** sets the prescreening FDR level, set to `0.20` in the article.

**`penalty`** selects `"lasso"`, `"enet"`, `"alasso"`, `"aenet"`, `"mcp"`, or `"scad"`. **`criterion`** selects `"bic"` or `"aic"` for penalty tuning. **`seed`** controls reproducible splitting and knockoff generation.

### KO and MKO arguments

**`knockoff_method`** selects `"Model-X"`, `"Fixed-X"`, or the correlation aware `"SCIT"` construction. **`corr_max`** is the SCIT clustering threshold and is ignored by Model X and Fixed X.

**`offset`** is the threshold numerator offset. `0` matches the article analysis and `1` is more conservative. **`M`** is the number of repeated knockoff constructions for MKO.

### DS and MDS arguments

**`prop`** is the fraction of events and censored observations assigned to the penalized Cox screening split. **`aggregation`** selects the mirror statistic: `"times"`, `"min"`, or `"plus"`.

**`offset`** is the threshold numerator offset. `0` matches the article analysis and `1` is more conservative. **`M`** is the number of repeated data splits for MDS.

## Four FDR Methods

Each method is available through `run_fdr_selection()`.

```r
ko <- run_fdr_selection(
  X, time, status,
  fdr_method = "ko",
  knockoff_method = "Model-X",
  offset = 0,
  penalty = "alasso"
)

mko <- run_fdr_selection(
  X, time, status,
  fdr_method = "mko",
  M = 10,
  knockoff_method = "Model-X",
  offset = 0,
  penalty = "alasso"
)

ds <- run_fdr_selection(
  X, time, status,
  fdr_method = "ds",
  prop = 0.80,
  aggregation = "times",
  offset = 0,
  penalty = "alasso"
)

mds <- run_fdr_selection(
  X, time, status,
  fdr_method = "mds",
  M = 10,
  prop = 0.80,
  aggregation = "times",
  offset = 0,
  penalty = "alasso"
)
```

1. **KO** generates one knockoff copy per protein and selects proteins whose penalized Cox importance exceeds that of their knockoff.
2. **MKO** repeats KO `M` times and aggregates discoveries by inclusion rate for more stable selection.
3. **DS** fits penalized Cox screening on one split and unpenalized Cox estimation on the other. Their agreement forms a mirror statistic.
4. **MDS** repeats DS `M` times and aggregates split specific discoveries by inclusion rate. MDS with AdaLasso provides the recommended article workflow.

All results contain `selected_features`, `selected_index`, `screened_index`, and `elapsed_minutes`. KO and DS also return the adaptive threshold. MKO and MDS return `inclusion_rate`.

## Reproducible Simulation

`article_scenarios()` reproduces the 36 unique combinations of signal variance, censoring, effect distribution, survival distribution, and ExpGamma shape.

```r
source("scripts/02_article_simulation.R")

scenario_result <- run_article_scenario(
  empirical_covariance = empirical_covariance,
  scenario = 1,
  replicate = 1,
  methods = c("mko", "mds"),
  M = 10
)
```

The complete study uses `n = 20,000`, `p = 500`, a 5% signal proportion, and 50 replicates per scenario. Run a smaller configuration first to validate the local environment.

## Real Data Analysis

The real data workflow performs FDR controlled panel selection on two thirds of participants, then divides the remainder into training and test subsets for Cox prediction. It compares MKO and MDS panels with BH, BY, BIC selected Lasso, and the all protein baseline.

```r
source("scripts/03_real_data_analysis.R")

real_result <- run_article_real_data_analysis(
  proteomics = X,
  time = time,
  status = status,
  covariates = X_cov,
  seed = 1
)

real_result$MDS$selection$selected_features
real_result$MDS$evaluation
```

## Dependencies

The core implementation uses R packages `MASS`, `Matrix`, `mvtnorm`, `survival`, `ncvreg`, `glmnet`, and `knockoff`. All are checked by `load_fdrbench_packages()` when `R/load_all.R` is sourced.

## Data Availability

UK Biobank Pharma Proteomics Project participant level data and derived inputs are not included. Access and preprocessing must comply with the relevant UK Biobank data access terms.

## Citation

Please cite the accompanying manuscript when using this code:

Wang, Q. and Wang, Y. *A Comprehensive Comparison on FDR Control Variable Selection Methods for Proteomics Survival Data Analysis*. Manuscript in preparation.
