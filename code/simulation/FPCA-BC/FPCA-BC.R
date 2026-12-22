# FPCA-BC simulation
# Work in simulation/ or simulation/FPCA-BC/. Run sections 1 to 3 in order.
# Required R packages: fdapace.

# 1. Choose the input and cases ----
data_folder <- "provided"  # Change to "generated" after running simulation data/generate_data.R.
features <- 60L            # c(60L, 200L, 1000L) for all feature counts
structures <- "overlap"    # c("nonoverlap", "overlap") for both structures
missing_rates <- 0.4       # c(0.4, 0.6) for both rates
seeds <- 1L                # 1:100 for all replicates

# 2. Define the FPCA-BC model ----
# Fit one FPCA-BC replicate. Use the observed time points of each curve.
fpca_bc_scores <- function(X, time) {
  if (!requireNamespace("fdapace", quietly = TRUE))
    stop("FPCA-BC requires the R package fdapace.")
  n <- length(X)
  opts <- list(dataType = "Sparse", userMu = list(t = time, mu = numeric(length(time))),
               plot = FALSE, methodXi = "CE", FVEthreshold = 0.99, kernel = "epan",
               nRegGrid = length(time))
  scores <- vapply(seq_along(X[[1L]]), function(j) {
    curves <- lapply(X, `[[`, j)
    obs <- lapply(curves, function(x) which(!is.na(x)))
    y <- Map(function(x, i) x[i], curves, obs)
    t <- lapply(obs, function(i) time[i])
    fit <- fdapace::FPCA(y, t, optns = opts)
    # Historical transformation uses the first eigenvalue itself.
    as.numeric(fit$xiEst[, 1L]) * fit$lambda[1L]
  }, numeric(n))
  stopifnot(all(is.finite(scores)))
  flip <- sign(scores[1L, ]) != sign(scores[1L, 1L])
  scores[, flip] <- -scores[, flip, drop = FALSE]
  scores
}

fpca_bc_plaid <- function(scores, method_dir, work_dir) {
  java <- Sys.which("java")
  if (!nzchar(java)) stop("FPCA-BC requires Java on PATH.")
  vendor <- file.path(method_dir, "penalizedplaid")
  jar <- file.path(vendor, "PenalizedPlaid.jar")
  stopifnot(file.exists(jar), file.exists(file.path(vendor, "weka.jar")))
  input <- file.path(work_dir, "scores.txt")
  output <- file.path(work_dir, "plaid")
  if (!dir.create(output)) stop("The Plaid output directory must be new.")
  utils::write.table(scores, input, row.names = FALSE, col.names = FALSE, sep = " ", dec = ".")
  args <- c("-Djava.awt.headless=true", "-jar", jar, paste0(output, "/"), input,
            paste0("nbrgenes=", nrow(scores)), paste0("nbrconditions=", ncol(scores)),
            "nbrofbiclusters=4", "GPE", "sample=1000", "burnin=1000")
  log <- system2(java, shQuote(args), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(log, "status")) || !any(grepl("End of the MCMC algorithm", log)))
    stop("Penalized Plaid failed. Check the Java installation.\n", paste(log, collapse = "\n"))
  membership <- function(prefix, n) {
    f <- file.path(output, paste0(prefix, "Estimate.GPE.K4.txt"))
    m <- unname(as.matrix(utils::read.table(f, colClasses = "integer")))
    stopifnot(nrow(m) == n, ncol(m) == 4L, all(m %in% 0:1))
    m
  }
  list(rho = membership("Rho", nrow(scores)), kappa = membership("Kappa", ncol(scores)),
       scores = scores, model = "GPE", burnin = 1000L, draws = 1000L)
}

fit_FPCA_BC <- function(data, method_dir, work_dir) {
  scores <- fpca_bc_scores(data$X, data$time)
  fit <- fpca_bc_plaid(scores, method_dir, work_dir)
  clusters <- lapply(seq_len(ncol(fit$rho)), function(k)
    list(subject = which(fit$rho[, k] != 0L), feature = which(fit$kappa[, k] != 0L)))
  list(clusters = clusters, fit = fit)
}

# Read each dataset, fit FPCA-BC, score the clusters and save the results.
run_FPCA_BC <- function(features, structures, missing_rates, seeds, data_folder) {
  root <- if (dir.exists("simulation data")) "." else ".."
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!interactive() && length(script) && script[1L] != "--file=-") {
    path <- gsub("~+~", " ", sub("^--file=", "", script[1L]), fixed = TRUE)
    if (basename(path) == "FPCA-BC.R" && basename(dirname(normalizePath(path))) == "FPCA-BC")
      root <- dirname(dirname(normalizePath(path)))
  }
  root <- normalizePath(root, mustWork = TRUE)
  method_dir <- file.path(root, "FPCA-BC")
  if (!file.exists(file.path(method_dir, "FPCA-BC.R")))
    stop("Set the working directory to simulation/ or simulation/FPCA-BC/.")
  if (length(data_folder) != 1L || !data_folder %in% c("provided", "generated"))
    stop('Choose "provided" or "generated" for data_folder.')
  input_dir <- file.path(root, "simulation data", data_folder)
  output_dir <- file.path(root, "results", "FPCA-BC")
  helpers <- file.path(root, "simulation data", "functions")
  source(file.path(helpers, "data.R"), local = TRUE)
  source(file.path(helpers, "score.R"), local = TRUE)
  source(file.path(helpers, "results.R"), local = TRUE)

  cases <- select_cases(features, structures, missing_rates, seeds)
  check_inputs(input_dir, cases)
  check_packages(c("fdapace"))
  checksums <- source_checksums(root, method_dir)
  tryCatch({
    for (i in seq_len(nrow(cases))) {
      case <- cases[i, ]
      if (result_exists(output_dir, data_folder, case$key)) next
      message("FPCA-BC  ", i, "/", nrow(cases), "  ", case$key, "  ", data_folder)
      input_file <- file.path(input_dir, case$file)
      dataset <- readRDS(input_file)
      validate_case(dataset, case$key)

      # Reserve the true coefficients for scoring.
      observations <- as_method_data(dataset[setdiff(names(dataset), c("U", "V", "strengths"))])
      model <- fit_replicate(fit_FPCA_BC, observations, method_dir)
      metrics <- score_clusters("FPCA-BC", dataset, model$clusters)
      save_result(output_dir, data_folder, case, model, metrics, checksums, input_file)
    }
  }, finally = {
    # Include any completed replicates if a longer run is interrupted.
    tables <- update_tables(output_dir)
  })
  invisible(tables)
}

# 3. Select this block and run it to write results/FPCA-BC/ ----
if (sys.nframe() == 0L) {
  FPCA_BC_results <- run_FPCA_BC(features, structures, missing_rates, seeds, data_folder)
}
