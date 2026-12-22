# 1. TriSfSVD ----
if (!dir.exists(file.path(tempdir(), "TriSfSVD"))) {
  install.packages("../../TriSfSVD/TriSfSVD_0.4.0.tar.gz",
                   repos = NULL, type = "source", lib = tempdir())
}
library(TriSfSVD, lib.loc = tempdir())
stopifnot(getNamespaceVersion("TriSfSVD") == "0.4.0")

# 2. Data and fit ----
source("R/table_pdf.R")
source("R/study.R")
source("R/paper.R")

load("real data/result_S1_missing.RData")
X <- standardize_eeg(result_S1_missing)

load("provided results/fit.RData")
# load("results/fit.RData")
layers <- fit$results_list

# 3. Sample clusters and associations ----
groups <- lapply(layers, eeg_retained_channels)
fit_assoc <- fit
for (k in 1:3) {
  excluded <- setdiff(seq_along(layers[[k]]$varphi_list), groups[[k]])
  for (j in excluded) fit_assoc$results_list[[k]]$varphi_list[[j]][] <- 0
}

set.seed(1)
assoc <- getClusterAssoc(
  fit = fit_assoc, X = X, n_clusters = 3,
  bootstrapping = TRUE, bootstrap_B = 1000, bootstrap_seed = 2025
)

# Label the sample clusters S1, S2 and S3 as in the paper.
ord <- order(lengths(assoc$sample_cluster))[c(1, 3, 2)]
cluster <- integer(length(X))
for (s in 1:3) cluster[assoc$sample_cluster[[ord[s]]]] <- s
table(cluster)

association <- list(mean = assoc$boot_mean[, ord], sd = assoc$se_hat[, ord])
dimnames(association$mean) <- dimnames(association$sd) <- list(paste0("F", 1:3), paste0("S", 1:3))
round(t(association$mean), 2)

# 4. Tables ----
out <- "figures and tables"
dir.create(out, showWarnings = FALSE)
fit_summary <- summarize_fit(fit)
eeg_write_tables(cluster, association, out)

# 5. Figures ----
write_eeg_figures(X, layers, cluster, groups, "real data", out)
write_eeg_examples(X, "real data", out)
