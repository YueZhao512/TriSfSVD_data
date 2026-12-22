# Tri-SfSVD simulation
# Work in simulation/ or simulation/Tri-SfSVD/. Run sections 1 to 3 in order.
# The bundled package requires energy, irlba, Matrix and softImpute.

# 1. Choose the input and cases ----
data_folder <- "provided"  # Change to "generated" after running simulation data/generate_data.R.
features <- 60L            # c(60L, 200L, 1000L) for all feature counts
structures <- "overlap"    # c("nonoverlap", "overlap") for both structures
missing_rates <- 0.4       # c(0.4, 0.6) for both rates
seeds <- 1L                # 1:100 for all replicates
n_cores <- 2L              # Use 1L for serial fitting. Full study fits can take time.

# 2. Define the Tri-SfSVD model ----
# Use the observed curves on the index grid 1:40, as in the same-domain study.
fit_TriSfSVD <- function(data, n_cores) {
  overlap <- data$structure == "overlap"
  fit <- TriSfSVD::Trisfsvd(
    X = data$X, k = 4L, time_grid = NULL,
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
    parallel = n_cores > 1L, n_cores = n_cores
  )
  list(fit = fit, clusters = TriSfSVD_clusters(fit, data), n_cores = n_cores)
}

# Use nonzero fitted coefficients. Within each feature, time varies fastest.
TriSfSVD_clusters <- function(fit, data) {
  stopifnot(length(fit$results_list) %in% 1:4)
  lapply(fit$results_list, function(layer) {
    phi <- layer$varphi_list
    values <- unlist(phi, use.names = FALSE)
    stopifnot(length(layer$u) == data$n, length(phi) == data$p, all(lengths(phi) == data$d),
              all(is.finite(layer$u)), all(is.finite(values)), is.finite(layer$s))
    list(subject = which(as.numeric(layer$u) != 0),
         feature = which(vapply(phi, function(v) any(v != 0), logical(1))),
         points = which(values != 0))
  })
}

# Install the local source archive once per session in a temporary library.
# This keeps any existing TriSfSVD installation intact.
load_study_package <- function(archive) {
  if (!file.exists(archive))
    stop("Missing ", archive, ". Keep TriSfSVD/ beside simulation/ in the code folder.")
  checksum <- unname(tools::md5sum(archive))
  lib <- file.path(tempdir(), paste0("TriSfSVD-", checksum))
  if ("TriSfSVD" %in% loadedNamespaces()) {
    loaded <- getNamespaceInfo("TriSfSVD", "path")
    if (!dir.exists(lib) || normalizePath(dirname(loaded)) != normalizePath(lib))
      stop("Another TriSfSVD build is loaded. Restart R and run this script in a fresh session.")
  } else {
    dir.create(lib, showWarnings = FALSE)
    if (!file.exists(file.path(lib, "TriSfSVD", "DESCRIPTION"))) {
      message("Installing the supplied TriSfSVD 0.4.0 in the session library.")
      utils::install.packages(archive, repos = NULL, type = "source", lib = lib, quiet = TRUE)
    }
    loadNamespace("TriSfSVD", lib.loc = lib)
  }
  stopifnot(as.character(getNamespaceVersion("TriSfSVD")) == "0.4.0",
            normalizePath(getNamespaceInfo("TriSfSVD", "path")) ==
              normalizePath(file.path(lib, "TriSfSVD"), mustWork = TRUE))
  checksum
}

# Read each dataset, call the package, score the clusters and save the results.
run_TriSfSVD <- function(features, structures, missing_rates, seeds, data_folder, n_cores = 2L) {
  root <- if (dir.exists("simulation data")) "." else ".."
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!interactive() && length(script) && script[1L] != "--file=-") {
    path <- gsub("~+~", " ", sub("^--file=", "", script[1L]), fixed = TRUE)
    if (basename(path) == "Tri-SfSVD.R" && basename(dirname(normalizePath(path))) == "Tri-SfSVD")
      root <- dirname(dirname(normalizePath(path)))
  }
  root <- normalizePath(root, mustWork = TRUE)
  method_dir <- file.path(root, "Tri-SfSVD")
  if (!file.exists(file.path(method_dir, "Tri-SfSVD.R")))
    stop("Set the working directory to simulation/ or simulation/Tri-SfSVD/.")
  if (length(data_folder) != 1L || !data_folder %in% c("provided", "generated"))
    stop('Choose "provided" or "generated" for data_folder.')
  if (length(n_cores) != 1L || !is.numeric(n_cores) || !is.finite(n_cores) ||
      n_cores < 1 || n_cores != floor(n_cores)) stop("Choose a positive integer for n_cores.")
  input_dir <- file.path(root, "simulation data", data_folder)
  output_dir <- file.path(root, "results", "Tri-SfSVD")
  helpers <- file.path(root, "simulation data", "functions")
  source(file.path(helpers, "data.R"), local = TRUE)
  source(file.path(helpers, "score.R"), local = TRUE)
  source(file.path(helpers, "results.R"), local = TRUE)

  cases <- select_cases(features, structures, missing_rates, seeds)
  check_inputs(input_dir, cases)
  check_packages(c("energy", "irlba", "Matrix", "softImpute"))
  archive <- file.path(dirname(root), "TriSfSVD", "TriSfSVD_0.4.0.tar.gz")
  checksums <- source_checksums(root, method_dir)
  checksums["../TriSfSVD/TriSfSVD_0.4.0.tar.gz"] <- load_study_package(archive)
  fit_case <- function(data, method_dir, work_dir) fit_TriSfSVD(data, n_cores)

  tryCatch({
    for (i in seq_len(nrow(cases))) {
      case <- cases[i, ]
      if (result_exists(output_dir, data_folder, case$key)) next
      message("Tri-SfSVD  ", i, "/", nrow(cases), "  ", case$key, "  ", data_folder)
      input_file <- file.path(input_dir, case$file)
      dataset <- readRDS(input_file)
      validate_case(dataset, case$key)

      # fit_replicate restores the random state saved after data generation.
      # The true coefficients enter only the scoring step.
      observations <- as_method_data(dataset[setdiff(names(dataset), c("U", "V", "strengths"))])
      model <- fit_replicate(fit_case, observations, method_dir)
      metrics <- score_clusters("Tri-SfSVD", dataset, model$clusters)
      save_result(output_dir, data_folder, case, model, metrics, checksums, input_file)
    }
  }, finally = {
    tables <- update_tables(output_dir)
  })
  invisible(tables)
}

# 3. Select this block and run it to write results/Tri-SfSVD/ ----
if (sys.nframe() == 0L) {
  TriSfSVD_results <- run_TriSfSVD(features, structures, missing_rates, seeds, data_folder, n_cores)
}
