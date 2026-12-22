# MFPCA-Kmean simulation
# Work in simulation/ or simulation/MFPCA-Kmean/. Run sections 1 to 3 in order.
# Required R packages: funData, MFPCA, fdapace.

# 1. Choose the input and cases ----
data_folder <- "provided"  # Change to "generated" after running simulation data/generate_data.R.
features <- 60L            # c(60L, 200L, 1000L) for all feature counts
structures <- "overlap"    # c("nonoverlap", "overlap") for both structures
missing_rates <- 0.4       # c(0.4, 0.6) for both rates
seeds <- 1L                # 1:100 for all replicates

# 2. Define the MFPCA-Kmean model ----
# Fit four multivariate components with one uFPCA expansion per feature.
fit_MFPCA_Kmean <- function(data, method_dir, work_dir) {
  sys.source(file.path(dirname(method_dir), "simulation data", "functions", "functional_helpers.R"),
             envir = environment())
  result_happ <- functional_pca(data)
  scores <- result_happ$scores
  stopifnot(nrow(scores) == data$n, ncol(scores) == 4L, all(is.finite(scores)))

  # K-means uses the first unscaled score.
  kmeans_result <- stats::kmeans(scores[, 1L], centers = 4L, nstart = 1000L)
  subject_matrix <- outer(kmeans_result$cluster, seq_len(4L), "==")
  clusters <- lapply(seq_len(ncol(subject_matrix)), function(k) {
    list(subject = which(subject_matrix[, k]))
  })
  list(clusters = clusters,
       fit = list(scores = scores, eigenvalues = result_happ$values, kmeans = kmeans_result))
}

# Read each dataset, fit MFPCA-Kmean, score the clusters and save the results.
run_MFPCA_Kmean <- function(features, structures, missing_rates, seeds, data_folder) {
  root <- if (dir.exists("simulation data")) "." else ".."
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!interactive() && length(script) && script[1L] != "--file=-") {
    path <- gsub("~+~", " ", sub("^--file=", "", script[1L]), fixed = TRUE)
    if (basename(path) == "MFPCA-Kmean.R" && basename(dirname(normalizePath(path))) == "MFPCA-Kmean")
      root <- dirname(dirname(normalizePath(path)))
  }
  root <- normalizePath(root, mustWork = TRUE)
  method_dir <- file.path(root, "MFPCA-Kmean")
  if (!file.exists(file.path(method_dir, "MFPCA-Kmean.R")))
    stop("Set the working directory to simulation/ or simulation/MFPCA-Kmean/.")
  if (length(data_folder) != 1L || !data_folder %in% c("provided", "generated"))
    stop('Choose "provided" or "generated" for data_folder.')
  input_dir <- file.path(root, "simulation data", data_folder)
  output_dir <- file.path(root, "results", "MFPCA-Kmean")
  helpers <- file.path(root, "simulation data", "functions")
  source(file.path(helpers, "data.R"), local = TRUE)
  source(file.path(helpers, "score.R"), local = TRUE)
  source(file.path(helpers, "results.R"), local = TRUE)

  cases <- select_cases(features, structures, missing_rates, seeds)
  check_inputs(input_dir, cases)
  check_packages(c("funData", "MFPCA", "fdapace"))
  checksums <- source_checksums(root, method_dir)
  tryCatch({
    for (i in seq_len(nrow(cases))) {
      case <- cases[i, ]
      if (result_exists(output_dir, data_folder, case$key)) next
      message("MFPCA-Kmean  ", i, "/", nrow(cases), "  ", case$key, "  ", data_folder)
      input_file <- file.path(input_dir, case$file)
      dataset <- readRDS(input_file)
      validate_case(dataset, case$key)

      # Reserve the true coefficients for scoring.
      observations <- as_method_data(dataset[setdiff(names(dataset), c("U", "V", "strengths"))])
      model <- fit_replicate(fit_MFPCA_Kmean, observations, method_dir)
      metrics <- score_clusters("MFPCA-Kmean", dataset, model$clusters)
      save_result(output_dir, data_folder, case, model, metrics, checksums, input_file)
    }
  }, finally = {
    # Include any completed replicates if a longer run is interrupted.
    tables <- update_tables(output_dir)
  })
  invisible(tables)
}

# 3. Select this block and run it to write results/MFPCA-Kmean/ ----
if (sys.nframe() == 0L) {
  MFPCA_Kmean_results <- run_MFPCA_Kmean(features, structures, missing_rates, seeds, data_folder)
}
