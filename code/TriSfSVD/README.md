# TriSfSVD

TriSfSVD implements sparse functional singular value decomposition methods for
identifying biclustering and triclustering structure in high-dimensional sparse
multivariate functional data.

The package estimates sparse functional components that describe coordinated
patterns across samples, variables, and time-domain subregions. It also includes
helpers for generating example data, refining sample-cluster associations, and
plotting observed versus reconstructed sample-feature-time patterns.

## Install version 0.4.0

The package requires R 4.1.0 or later. It uses the name `TriSfSVD`.
To keep any earlier installation, start a fresh R session in the folder
containing `TriSfSVD_0.4.0.tar.gz`. Install any missing dependencies listed
below. The following example loads this build from a temporary library
for the current R session.

```r
lib <- file.path(tempdir(), "trisfsvd-library")
dir.create(lib, showWarnings = FALSE)
install.packages("TriSfSVD_0.4.0.tar.gz", repos = NULL, type = "source", lib = lib)
library(TriSfSVD, lib.loc = lib)
stopifnot(as.character(getNamespaceVersion("TriSfSVD")) == "0.4.0")
```

## Fitting method

`Trisfsvd()` implements the weighted normalization in `method_scale1.R`.
After each tuning step, it divides every feature loading by the same global
scale. The squared scale is the sum of squared loading coefficients plus
the sum of the feature roughness penalties, each multiplied by its selected
smoothing parameter. Zero loadings stay zero.

The sample update sets `c_val` to zero. Candidate scores for alpha, lambda
and theta use scale 1. Gamma selection and the final component scale use
the observed residual after subtracting earlier components.

Use the default `time_grid = NULL` for the same-domain simulations.
It uses the index grid for each feature. For irregularly sampled curves,
`time_grid` accepts a vector or a list of feature-specific grids.
See `?Trisfsvd` and `?alignIrregularData` for details.

## Dependencies

TriSfSVD imports the following R packages:

- `energy`
- `irlba`
- `Matrix`
- `parallel`
- `softImpute`
- `stats`
- `utils`

Install missing dependencies with:

```r
install.packages(c("energy", "irlba", "Matrix", "softImpute"))
```

## Main Functions

- `alignIrregularData()` aligns subject-specific times within each feature.
- `Trisfsvd()`: fit sparse functional SVD components and recover sample and
  feature clusters.
- `genData()`: generate synthetic sparse multivariate functional data in the
  nested-list format expected by `Trisfsvd()`.
- `getClusterAssoc()`: refine sample clusters and summarize their association
  with component-specific feature clusters.
- `plotResult()`: visualize observed and reconstructed functional patterns for
  paired sample and feature clusters.

## Data Format

Input data are stored as a nested list:

```r
X[[sample_index]][[feature_index]][domain_index]
```

The outer list indexes samples. Each sample contains a list of functional
variables. Each variable is a numeric vector observed over the functional
domain. Missing values should be represented as `NA`.

For example, `genData()` returns both complete and sparse data:

- `sim$X_list`: complete nested-list data without missing values.
- `sim$X_list_na`: nested-list data with randomly inserted `NA` values.
- `sim$U`, `sim$V`, `sim$D`: latent signal objects used to generate the data.
- `sim$subject_groups` and `sim$feature_groups`: true sample and feature groups.

## Basic example

This short example uses two components and small tuning grids. The study
settings for the full simulation are given below.

```r
set.seed(2)

sim <- genData(
  n_samples = 40,
  true_rank = 4,
  n_features = 10,
  domain_points = 30,
  noise_sd = 0.2,
  missing_rate = 0.5,
  signal_means = NULL,
  signal_sd = 0.02
)

gamma_grid <- c(0, 0.05, 0.5)
theta_grid <- c(0, 0.01, 0.1)
lambda_grid <- c(0, 0.1, 1)
alpha_grid <- c(0, 1, 10)

fit <- Trisfsvd(
  X = sim$X_list_na,
  k = 2,
  gamma_candidates = gamma_grid,
  theta_candidates = theta_grid,
  lambda_candidates = lambda_grid,
  alpha_candidates = alpha_grid,
  max_outer_iter = 3,
  tol_outer = 2e-3,
  verbose = TRUE,
  use_sgl = TRUE,
  max_iter = 2000,
  eps = 1e-4,
  theta_adaptive_power = 0,
  lambda_adaptive_power = 0,
  gamma_adaptive_power = 0.5,
  extend_weight_domain = 0.5,
  extend_weight_u = 0.5,
  extend_weight_smooth = 0,
  extend_weight_group = 0,
  subj_overlap = TRUE,
  var_overlap = TRUE,
  subreg_overlap = TRUE,
  parallel = FALSE,
  backtracking = TRUE
)

fit$sample_cluster
fit$feature_cluster
fit$variance_explained
fit$BIC_score
```

## Simulation settings

The following example uses one file supplied with the simulation study.
Run it from the `code/TriSfSVD` folder after loading the package.
This fit uses the full tuning grids and can take considerable time.

```r
z <- readRDS(file.path("..", "simulation", "simulation data", "provided",
                       "p60_overlap_mr40", "p60_overlap_mr40_rep001.rds"))
overlap <- z$structure == "overlap"
columns <- split(seq_len(ncol(z$X)), rep(seq_len(z$p), each = z$d))
X <- lapply(seq_len(z$n), function(i) unname(lapply(columns, function(j) z$X[i, j])))
assign(".Random.seed", z$rng, envir = .GlobalEnv)
study_fit <- Trisfsvd(
  X = X, k = 4L,
  gamma_candidates = c(0, .00001, .0001, .001, .005, .01, .05, .1, .5, 1, 5, 10, 50, 100),
  alpha_candidates = c(.001, .01, .1, 1, 10, 15, 20, 50, 100, 200, 500, 1000),
  theta_candidates = c(0, .001, .005, .01, .05, .1, .5, 1, 5, 10, 50),
  lambda_candidates = c(0, .001, .005, .01, .05, .1, .5, 1, 5, 10, 50),
  max_outer_iter = 30L, tol_outer = .002, max_iter = 40000L, eps = 1e-4,
  gamma_adaptive_power = 2, theta_adaptive_power = 2, lambda_adaptive_power = 2,
  extend_weight_domain = 0, extend_weight_smooth = 0,
  extend_weight_group = 0, extend_weight_u = 0,
  subj_overlap = overlap, var_overlap = overlap, subreg_overlap = TRUE,
  use_sgl = TRUE, backtracking = TRUE, verbose = FALSE,
  parallel = FALSE
)
```

## Cluster Association and Plotting

After fitting the model, use `getClusterAssoc()` to refine sample clusters and
summarize their association with fitted feature clusters. Then use `plotResult()`
to inspect the fitted sample-feature-time patterns.

```r
assoc <- getClusterAssoc(
  fit = fit,
  X = sim$X_list_na,
  n_clusters = 2
)

assoc$sample_cluster
assoc$feature_cluster
assoc$dcov_stat_matrix

plotResult(
  fit = fit,
  X = sim$X_list_na,
  sample_cluster = assoc$sample_cluster,
  feature_cluster = assoc$feature_cluster,
  mean = TRUE,
  show_variables = 3
)
```

## Returned Objects

`Trisfsvd()` returns a list containing:

- `results_list`: fitted rank-1 components, including sample scores, functional
  loadings, selected tuning parameters, and model-selection summaries.
- `sample_cluster`: sample indices with nonzero fitted sample scores for each
  extracted component.
- `feature_cluster`: feature indices whose fitted loading functions are not
  identically zero for each extracted component.
- `variance_explained`: cumulative proportion of variation explained by the
  extracted components.
- `BIC_score`: BIC scores for the extracted components.
- `time_grid`: time coordinates for each feature.

`getClusterAssoc()` returns refined sample clusters, fitted feature clusters,
and distance-covariance summaries. If `bootstrapping = TRUE`, it also returns
the full-sample distance correlations (`dcor_hat`), bootstrap means
(`boot_mean`), standard errors (`se_hat`), and confidence intervals.

## Parallel Computation

Set `parallel = TRUE` in `Trisfsvd()` to evaluate tuning-parameter paths using
multiple cores:

```r
fit_parallel <- Trisfsvd(
  X = sim$X_list_na,
  k = 2,
  gamma_candidates = gamma_grid,
  theta_candidates = theta_grid,
  lambda_candidates = lambda_grid,
  alpha_candidates = alpha_grid,
  extend_weight_domain = 0.5,
  extend_weight_u = 0.5,
  extend_weight_smooth = 0,
  extend_weight_group = 0,
  subj_overlap = TRUE,
  var_overlap = TRUE,
  subreg_overlap = TRUE,
  parallel = TRUE,
  n_cores = 2,
  backtracking = TRUE
)
```

Choose `n_cores` based on the number of available CPU cores and the memory
required by your data set.

## Local Build and Check

From the package root:

```sh
R CMD build .
R CMD check TriSfSVD_0.4.0.tar.gz
```

From the parent directory:

```sh
R CMD build TriSfSVD
R CMD check TriSfSVD_0.4.0.tar.gz
```

## License

TriSfSVD is released under the MIT license.
