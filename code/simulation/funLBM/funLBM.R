# funLBM simulation
# Work in simulation/ or simulation/funLBM/. Run sections 1 to 3 in order.
# Required R packages: funData, MFPCA, fdapace, funLBM, funFEM.

# 1. Choose the input and cases ----
data_folder <- "provided"  # Change to "generated" after running simulation data/generate_data.R.
features <- 60L            # c(60L, 200L, 1000L) for all feature counts
structures <- "overlap"    # c("nonoverlap", "overlap") for both structures
missing_rates <- 0.4       # c(0.4, 0.6) for both rates
seeds <- 1L                # 1:100 for all replicates

# 2. Define the funLBM model ----
# Adapted from funlbm_tri_simulation_project1.R. Candidate order matters for the RNG.
fit_funLBM <- function(data, method_dir, work_dir) {
  sys.source(file.path(dirname(method_dir), "simulation data", "functions", "functional_helpers.R"), envir = environment())
  model <- functional_pca(data, "funLBM")
  x <- functional_array(model)

  best <- NULL
  best_icl <- -Inf
  history <- list()
  for (K in c(2L, 4L, 6L)) {
    for (L in c(2L, 4L, 6L)) {
      candidate <- tryCatch({
        fit <- funLBM::funLBM(
          X = x, K = K, L = L, maxit = 50L, burn = 25L, basis.name = "fourier",
          nbasis = 15L, nbinit = 1L, gibbs.it = 3L, display = FALSE,
          init = "funFEM", mc.cores = 1L
        )
        icl <- if (is.null(fit$icl)) fit$ICL else fit$icl
        if (is.null(icl)) stop("Missing ICL in the funLBM output.")
        icl <- as.numeric(icl)[1L]
        if (!is.na(icl) && icl > best_icl) {
          best <- fit
          best_icl <- icl
        }
        data.frame(K = K, L = L, icl = icl, status = "ok", error = "")
      }, error = function(e) {
        data.frame(K = K, L = L, icl = NA_real_, status = "failed", error = conditionMessage(e))
      })
      history[[length(history) + 1L]] <- candidate
    }
  }
  grid <- do.call(rbind, history)
  if (is.null(best)) {
    stop("No funLBM candidate had a usable ICL. ", paste(unique(grid$error), collapse = " "))
  }

  # The K x L Cartesian product gives the estimated biclusters.
  subjects <- as.integer(best$row_clust)
  features <- as.integer(best$col_clust)
  stopifnot(length(subjects) == length(data$X), length(features) == data$p)
  clusters <- vector("list", best$K * best$L)
  for (i in seq_len(best$K)) {
    for (j in seq_len(best$L)) {
      clusters[[(i - 1L) * best$L + j]] <- list(
        subject = which(subjects == i), feature = which(features == j)
      )
    }
  }
  list(clusters = clusters,
       fit = list(K = best$K, L = best$L, row_clust = subjects,
                  col_clust = features, icl = best_icl, grid = grid,
                  scores = model$scores, eigenvalues = model$values))
}

# Read each dataset, fit funLBM, score the clusters and save the results.
run_funLBM <- function(features, structures, missing_rates, seeds, data_folder) {
  root <- if (dir.exists("simulation data")) "." else ".."
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!interactive() && length(script) && script[1L] != "--file=-") {
    path <- gsub("~+~", " ", sub("^--file=", "", script[1L]), fixed = TRUE)
    if (basename(path) == "funLBM.R" && basename(dirname(normalizePath(path))) == "funLBM")
      root <- dirname(dirname(normalizePath(path)))
  }
  root <- normalizePath(root, mustWork = TRUE)
  method_dir <- file.path(root, "funLBM")
  if (!file.exists(file.path(method_dir, "funLBM.R")))
    stop("Set the working directory to simulation/ or simulation/funLBM/.")
  if (length(data_folder) != 1L || !data_folder %in% c("provided", "generated"))
    stop('Choose "provided" or "generated" for data_folder.')
  input_dir <- file.path(root, "simulation data", data_folder)
  output_dir <- file.path(root, "results", "funLBM")
  helpers <- file.path(root, "simulation data", "functions")
  source(file.path(helpers, "data.R"), local = TRUE)
  source(file.path(helpers, "score.R"), local = TRUE)
  source(file.path(helpers, "results.R"), local = TRUE)

  cases <- select_cases(features, structures, missing_rates, seeds)
  check_inputs(input_dir, cases)
  check_packages(c("funData", "MFPCA", "fdapace", "funLBM", "funFEM"))
  checksums <- source_checksums(root, method_dir)
  tryCatch({
    for (i in seq_len(nrow(cases))) {
      case <- cases[i, ]
      if (result_exists(output_dir, data_folder, case$key)) next
      message("funLBM  ", i, "/", nrow(cases), "  ", case$key, "  ", data_folder)
      input_file <- file.path(input_dir, case$file)
      dataset <- readRDS(input_file)
      validate_case(dataset, case$key)

      # Reserve the true coefficients for scoring.
      observations <- as_method_data(dataset[setdiff(names(dataset), c("U", "V", "strengths"))])
      model <- fit_replicate(fit_funLBM, observations, method_dir)
      metrics <- score_clusters("funLBM", dataset, model$clusters)
      save_result(output_dir, data_folder, case, model, metrics, checksums, input_file)
    }
  }, finally = {
    # Include any completed replicates if a longer run is interrupted.
    tables <- update_tables(output_dir)
  })
  invisible(tables)
}

# 3. Select this block and run it to write results/funLBM/ ----
if (sys.nframe() == 0L) {
  funLBM_results <- run_funLBM(features, structures, missing_rates, seeds, data_folder)
}
