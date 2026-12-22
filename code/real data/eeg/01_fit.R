# 1. TriSfSVD ----
if (!dir.exists(file.path(tempdir(), "TriSfSVD"))) {
  install.packages("../../TriSfSVD/TriSfSVD_0.4.0.tar.gz",
                   repos = NULL, type = "source", lib = tempdir())
}
library(TriSfSVD, lib.loc = tempdir())
stopifnot(getNamespaceVersion("TriSfSVD") == "0.4.0")

# 2. Data ----
source("R/study.R")
load("real data/result_S1_missing.RData")
X <- standardize_eeg(result_S1_missing)

# 3. Fit ----
n_cores <- 2L
set.seed(20260714)
fit <- Trisfsvd(
  X = X, k = 3L, time_grid = NULL,
  alpha_candidates = c(0, 10, 100, 1000, 2000),
  theta_candidates = c(0, 1, 5, 10, 20, 50),
  lambda_candidates = c(0, .5, 1, 2),
  gamma_candidates = c(0, .00001, .0001, .001, .005, .01, .05, .1, .5, 1, 5, 10, 50, 100),
  gamma_adaptive_power = 2, theta_adaptive_power = 2, lambda_adaptive_power = 2,
  extend_weight_domain = 1.35, extend_weight_smooth = 1.8,
  extend_weight_group = 1L, extend_weight_u = 1,
  max_outer_iter = 10L, tol_outer = .01, max_iter = 1000L, eps = .0001,
  use_sgl = TRUE, backtracking = TRUE, L_init = NULL,
  subj_overlap = TRUE, var_overlap = TRUE, subreg_overlap = TRUE,
  parallel = n_cores > 1L, n_cores = n_cores, verbose = TRUE
)

# 4. Save ----
dir.create("results", showWarnings = FALSE)
save(fit, file = "results/fit.RData")
