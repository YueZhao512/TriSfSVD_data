# funCC simulation
# Work in simulation/ or simulation/funCC/. Run sections 1 to 3 in order.
# Required R packages: funData, MFPCA, fdapace, FunCC.

# 1. Choose the input and cases ----
data_folder <- "provided"  # Change to "generated" after running simulation data/generate_data.R.
features <- 60L            # c(60L, 200L, 1000L) for all feature counts
structures <- "overlap"    # c("nonoverlap", "overlap") for both structures
missing_rates <- 0.4       # c(0.4, 0.6) for both rates
seeds <- 1L                # 1:100 for all replicates

# 2. Define the funCC model ----
# Adapted from the oriented-membership version of funcc_tri_simulation_project1.R.
fit_funCC <- function(data, method_dir, work_dir) {
  sys.source(file.path(dirname(method_dir), "simulation data", "functions", "functional_helpers.R"), envir = environment())
  model <- functional_pca(data, "FunCC")
  result <- FunCC::funcc_biclust(
    functional_array(model), delta = 0.1, theta = 1, number = 500L,
    alpha = 1, beta = 1, const_alpha = TRUE, const_beta = TRUE
  )
  # Orient both membership matrices with one column per bicluster.
  orient <- function(x, n) {
    m <- as.matrix(x) != 0
    if (nrow(m) == n) return(m)
    if (ncol(m) == n) return(t(m))
    stop("Unexpected FunCC membership dimensions.")
  }
  rows <- orient(result[[1L]]@RowxNumber, length(data$X))
  cols <- orient(result[[1L]]@NumberxCol, data$p)
  stopifnot(ncol(rows) == ncol(cols))
  clusters <- lapply(seq_len(ncol(rows)), function(k) {
    list(subject = which(rows[, k]), feature = which(cols[, k]))
  })
  list(clusters = clusters,
       fit = list(row_membership = rows, feature_membership = cols,
                  parameters = result$parameter, scores = model$scores,
                  eigenvalues = model$values))
}

# Read each dataset, fit funCC, score the clusters and save the results.
run_funCC <- function(features, structures, missing_rates, seeds, data_folder) {
  root <- if (dir.exists("simulation data")) "." else ".."
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!interactive() && length(script) && script[1L] != "--file=-") {
    path <- gsub("~+~", " ", sub("^--file=", "", script[1L]), fixed = TRUE)
    if (basename(path) == "funCC.R" && basename(dirname(normalizePath(path))) == "funCC")
      root <- dirname(dirname(normalizePath(path)))
  }
  root <- normalizePath(root, mustWork = TRUE)
  method_dir <- file.path(root, "funCC")
  if (!file.exists(file.path(method_dir, "funCC.R")))
    stop("Set the working directory to simulation/ or simulation/funCC/.")
  if (length(data_folder) != 1L || !data_folder %in% c("provided", "generated"))
    stop('Choose "provided" or "generated" for data_folder.')
  input_dir <- file.path(root, "simulation data", data_folder)
  output_dir <- file.path(root, "results", "funCC")
  helpers <- file.path(root, "simulation data", "functions")
  source(file.path(helpers, "data.R"), local = TRUE)
  source(file.path(helpers, "score.R"), local = TRUE)
  source(file.path(helpers, "results.R"), local = TRUE)

  cases <- select_cases(features, structures, missing_rates, seeds)
  check_inputs(input_dir, cases)
  check_packages(c("funData", "MFPCA", "fdapace", "FunCC"))
  checksums <- source_checksums(root, method_dir)
  tryCatch({
    for (i in seq_len(nrow(cases))) {
      case <- cases[i, ]
      if (result_exists(output_dir, data_folder, case$key)) next
      message("funCC  ", i, "/", nrow(cases), "  ", case$key, "  ", data_folder)
      input_file <- file.path(input_dir, case$file)
      dataset <- readRDS(input_file)
      validate_case(dataset, case$key)

      # Reserve the true coefficients for scoring.
      observations <- as_method_data(dataset[setdiff(names(dataset), c("U", "V", "strengths"))])
      model <- fit_replicate(fit_funCC, observations, method_dir)
      metrics <- score_clusters("funCC", dataset, model$clusters)
      save_result(output_dir, data_folder, case, model, metrics, checksums, input_file)
    }
  }, finally = {
    # Include any completed replicates if a longer run is interrupted.
    tables <- update_tables(output_dir)
  })
  invisible(tables)
}

# 3. Select this block and run it to write results/funCC/ ----
if (sys.nframe() == 0L) {
  funCC_results <- run_funCC(features, structures, missing_rates, seeds, data_folder)
}
