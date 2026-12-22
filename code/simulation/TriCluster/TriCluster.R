# TriCluster simulation
# Work in simulation/ or simulation/TriCluster/. Run sections 1 to 3 in order.
# Required R packages: funData, MFPCA, fdapace.

# 1. Choose the input and cases ----
data_folder <- "provided"  # Change to "generated" after running simulation data/generate_data.R.
features <- 60L            # c(60L, 200L, 1000L) for all feature counts
structures <- "overlap"    # c("nonoverlap", "overlap") for both structures
missing_rates <- 0.4       # c(0.4, 0.6) for both rates
seeds <- 1L                # 1:100 for all replicates

# 2. Define the TriCluster model ----
# Fit TriCluster using the final minimum feature counts recorded for Figure 1.
tri_min_features <- function(data, method_dir) {
  schedule <- utils::read.csv(file.path(method_dir, "thresholds.csv"), stringsAsFactors = FALSE)
  ok <- schedule$p == data$p & schedule$structure == data$structure &
        schedule$missing_rate == data$missing_rate & schedule$seed == data$seed
  k <- schedule$min_features[ok]
  if (length(k) != 1L || is.na(k) || k < 2 || k > data$p)
    stop("No unique TriCluster threshold for this simulation setting.")
  as.integer(k)
}

tri_compile <- function(method_dir) {
  compiler <- Sys.which(Sys.getenv("CXX", unset = "c++"))
  if (!nzchar(compiler)) stop("TriCluster needs a C++11 compiler on PATH. Set CXX to its executable.")
  src <- file.path(method_dir, "src", "triCluster.cpp")
  binary <- file.path(tempdir(), paste0("triCluster-", unname(tools::md5sum(src))))
  if (!file.exists(binary)) {
    tmp <- tempfile("building-", tmpdir = tempdir())
    log <- system2(compiler, c("-O3", "-std=c++11", shQuote(src), "-o", shQuote(tmp)),
                   stdout = TRUE, stderr = TRUE)
    if (!is.null(attr(log, "status")) || !file.rename(tmp, binary))
      stop("Could not build TriCluster.\n", paste(log, collapse = "\n"))
  }
  binary
}

tri_reconstruct <- function(X, time) {
  for (pkg in c("MFPCA", "funData", "fdapace"))
    if (!requireNamespace(pkg, quietly = TRUE)) stop("TriCluster requires the R package ", pkg)
  variables <- lapply(seq_along(X[[1L]]), function(j) {
    curves <- lapply(X, `[[`, j)
    idx <- lapply(curves, function(x) which(!is.na(x)))
    y <- Map(function(x, i) x[i], curves, idx)
    t <- lapply(idx, function(i) time[i])
    funData::as.funData(funData::irregFunData(argvals = t, X = y))
  })
  aa <- funData::multiFunData(variables)
  expansions <- replicate(length(aa), list(type = "uFPCA"), simplify = FALSE)
  model <- MFPCA::MFPCA(aa, M = 4, uniExpansions = expansions, fit = TRUE)
  lapply(seq_along(model$fit), function(j) model$fit[[j]]@X)
}

tri_write_input <- function(mats, path) {
  p <- length(mats)
  n <- nrow(mats[[1L]])
  d <- ncol(mats[[1L]])
  stopifnot(all(vapply(mats, function(x)
    nrow(x) == n && ncol(x) == d && all(is.finite(x)), logical(1))))
  con <- file(path, "w")
  on.exit(close(con))
  writeLines(c(paste0("Total Times:\t", d), paste0("Total Samples:\t", n),
               paste0("Total Genes:\t", p)), con)
  header <- paste(c("ID", "NAME", paste0("S-", seq_len(n) - 1L)), collapse = "\t")
  for (t in seq_len(d)) {
    # The external program expects zero-based time, feature and subject identifiers.
    writeLines(c(paste0("Time\t", t - 1L), header), con)
    rows <- vapply(seq_len(p), function(j)
      paste(j - 1L, paste0("G-", j - 1L), paste(mats[[j]][, t], collapse = "\t"), sep = "\t"),
      character(1))
    writeLines(rows, con)
  }
}

tri_read_clusters <- function(path, p, n, d) {
  x <- readLines(path, warn = FALSE)
  starts <- grep("^Cluster [0-9]+:", x)
  total <- as.integer(sub("^Clusters#:[[:space:]]*", "", grep("^Clusters#:", x, value = TRUE)))
  stopifnot(length(total) == 1L, total == length(starts))
  if (!length(starts)) return(list())
  ends <- c(starts[-1L] - 1L, length(x))
  lapply(seq_along(starts), function(i) {
    block <- x[starts[i]:ends[i]]
    indices <- function(pattern) {
      matches <- unlist(regmatches(block, gregexpr(pattern, block)), use.names = FALSE)
      sort(unique(as.integer(sub("^[^0-9]+", "", matches)) + 1L))
    }
    subjects <- indices("S-[0-9]+")
    features <- indices("G-[0-9]+")
    times <- indices("Time:[[:space:]]*[0-9]+")
    dims <- grep("^\\|T\\|x", block, value = TRUE)
    sizes <- as.integer(strsplit(sub("^.*: *", "", dims), "x", fixed = TRUE)[[1L]])
    stopifnot(identical(sizes, lengths(list(times, subjects, features))),
              all(subjects %in% seq_len(n)), all(features %in% seq_len(p)),
              all(times %in% seq_len(d)))
    points <- as.integer(outer(times, (features - 1L) * d, "+"))
    list(subject = subjects, feature = features, points = points)
  })
}

fit_TriCluster <- function(data, method_dir, work_dir) {
  k <- tri_min_features(data, method_dir)
  binary <- tri_compile(method_dir)
  mats <- tri_reconstruct(data$X, data$time)
  # Short names are required by the original C++ argument parser.
  old <- setwd(work_dir)
  on.exit(setwd(old))
  tri_write_input(mats, "input.txt")
  args <- c("-finput.txt", sprintf("-s[2,2,%d]", k), "-rclusters.txt", "-o1", "-b")
  status <- system2(binary, shQuote(args), stdout = FALSE, stderr = "tri-error.log")
  if (status != 0L || !file.exists("clusters.txt"))
    stop("TriCluster failed.\n", paste(readLines("tri-error.log", warn = FALSE), collapse = "\n"))
  clusters <- tri_read_clusters("clusters.txt", data$p, length(data$X), length(data$time))
  times <- lapply(clusters, function(z) sort(unique((z$points - 1L) %% length(data$time) + 1L)))
  list(clusters = clusters, fit = list(min_size = c(time = 2L, subject = 2L, feature = k),
                                       times = times, components = 4L))
}

# Read each dataset, fit TriCluster, score the clusters and save the results.
run_TriCluster <- function(features, structures, missing_rates, seeds, data_folder) {
  root <- if (dir.exists("simulation data")) "." else ".."
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!interactive() && length(script) && script[1L] != "--file=-") {
    path <- gsub("~+~", " ", sub("^--file=", "", script[1L]), fixed = TRUE)
    if (basename(path) == "TriCluster.R" && basename(dirname(normalizePath(path))) == "TriCluster")
      root <- dirname(dirname(normalizePath(path)))
  }
  root <- normalizePath(root, mustWork = TRUE)
  method_dir <- file.path(root, "TriCluster")
  if (!file.exists(file.path(method_dir, "TriCluster.R")))
    stop("Set the working directory to simulation/ or simulation/TriCluster/.")
  if (length(data_folder) != 1L || !data_folder %in% c("provided", "generated"))
    stop('Choose "provided" or "generated" for data_folder.')
  input_dir <- file.path(root, "simulation data", data_folder)
  output_dir <- file.path(root, "results", "TriCluster")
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
      message("TriCluster  ", i, "/", nrow(cases), "  ", case$key, "  ", data_folder)
      input_file <- file.path(input_dir, case$file)
      dataset <- readRDS(input_file)
      validate_case(dataset, case$key)

      # Reserve the true coefficients for scoring.
      observations <- as_method_data(dataset[setdiff(names(dataset), c("U", "V", "strengths"))])
      model <- fit_replicate(fit_TriCluster, observations, method_dir)
      metrics <- score_clusters("TriCluster", dataset, model$clusters)
      save_result(output_dir, data_folder, case, model, metrics, checksums, input_file)
    }
  }, finally = {
    # Include any completed replicates if a longer run is interrupted.
    tables <- update_tables(output_dir)
  })
  invisible(tables)
}

# 3. Select this block and run it to write results/TriCluster/ ----
if (sys.nframe() == 0L) {
  TriCluster_results <- run_TriCluster(features, structures, missing_rates, seeds, data_folder)
}
