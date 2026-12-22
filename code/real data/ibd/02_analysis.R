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
source("R/tables.R")
source("R/figures.R")

load("real data/result_200_standardized.RData")
X <- std_A
clinical <- read.csv("real data/clinical.csv")

load("provided results/fit.RData")
# load("results/fit.RData")
layers <- fit$results_list

# 3. Sample clusters and associations ----
set.seed(1)
assoc <- getClusterAssoc(
  fit = fit, X = X, n_clusters = 3,
  bootstrapping = TRUE, bootstrap_B = 1000, bootstrap_seed = 2025
)

# Label the sample clusters S1, S2 and S3 as in the paper.
ord <- order(lengths(assoc$sample_cluster))
cluster <- integer(length(X))
for (s in 1:3) cluster[assoc$sample_cluster[[ord[s]]]] <- s
table(cluster)

association <- list(mean = assoc$boot_mean[, ord], sd = assoc$se_hat[, ord])
dimnames(association$mean) <- dimnames(association$sd) <- list(paste0("F", 1:3), paste0("S", 1:3))
round(t(association$mean), 3)

# 4. Tables ----
out <- "figures and tables"
dir.create(out, showWarnings = FALSE)
fit_summary <- summarize_fit(fit)
phenotype <- ibd_phenotype(clinical, cluster)
write_ibd_tables(phenotype, association, out)
groups <- ibd_pathway_tables(layers, "real data", out)

# 5. Figures ----
write_ibd_figures(X, layers, cluster, groups, out)
