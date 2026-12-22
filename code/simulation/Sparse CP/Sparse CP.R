# Sparse CP simulation
# Work in simulation/ or simulation/Sparse CP/. Run sections 1 to 3 in order.
# Required R packages: fdapace.

# 1. Choose the input and cases ----
data_folder <- "provided"  # Change to "generated" after running simulation data/generate_data.R.
features <- 60L            # c(60L, 200L, 1000L) for all feature counts
structures <- "overlap"    # c("nonoverlap", "overlap") for both structures
missing_rates <- 0.4       # c(0.4, 0.6) for both rates
seeds <- 1L                # 1:100 for all replicates

# 2. Define the Sparse CP model ----
# Base R implementation of the signed three-mode updates in Allen's sparse_cp_bic
# with orthogonality constraints disabled. The MATLAB implementation remains available.
cp_unit <- function(x) {
  v <- sqrt(sum(x * x))
  if (v > 0) x / v else x
}

cp_soft_unit <- function(x, lambda) {
  if (lambda > 0) x <- sign(x) * pmax(0, abs(x) - lambda)
  cp_unit(x)
}

cp_candidate <- function(Xp, Xt, energy, lambda, initial, mode, maxit = 500L) {
  # Xp and Xt unfold the same residual with features or times varying fastest.
  p <- nrow(Xp)
  d <- nrow(Xt)
  n <- length(initial[[3L]])
  a <- initial[[1L]]
  h <- initial[[2L]]
  cvec <- initial[[3L]]
  for (i in seq_len(maxit)) {
    prev_a <- a
    prev_h <- h
    prev_c <- cvec
    Zt <- matrix(crossprod(Xt, h), p, n)
    a <- cp_soft_unit(drop(Zt %*% cvec), lambda[1L])
    Zp <- matrix(crossprod(Xp, a), d, n)
    h <- cp_soft_unit(drop(Zp %*% cvec), lambda[2L])
    cvec <- cp_soft_unit(drop(crossprod(Zp, h)), lambda[3L])
    change <- sqrt(sum((a - prev_a)^2) / sum(prev_a^2)) +
              sqrt(sum((h - prev_h)^2) / sum(prev_h^2)) +
              sqrt(sum((cvec - prev_c)^2) / sum(prev_c^2))
    # A zero solution yields 0/0 on the following sweep and is retained.
    if (!isTRUE(change > 1e-6)) break
  }
  zc <- drop(crossprod(Zp, h))
  weight <- sum(zc * cvec)
  Zt <- matrix(crossprod(Xt, h), p, n)
  z <- list(drop(Zt %*% cvec), drop(Zp %*% cvec), zc)
  factors <- list(a, h, cvec)
  delta <- max(vapply(1:3, function(j)
    sqrt(sum((cp_soft_unit(z[[j]], lambda[j]) - factors[[j]])^2)), numeric(1L)))
  nonzeros <- vapply(factors, function(x) sum(x != 0), integer(1L))
  # A nonzero component has unit-norm factors and weight equal to the
  # projection on the residual. Thus SSE after deflation is energy - weight^2.
  nt <- length(Xp)
  bic <- log((energy - weight^2) / nt) + log(nt) / nt * nonzeros[mode]
  stopifnot(is.finite(bic), is.finite(weight), is.finite(delta))
  list(factors = factors, weight = weight, bic = bic, delta = delta,
       nonzeros = nonzeros, lambda = lambda, contractions = z)
}

fit_sparse_r <- function(Y, p) {
  # Y has one column per subject. Within each column, time varies fastest.
  n <- ncol(Y)
  d <- 40L
  stopifnot(nrow(Y) == d * p, n == 100L)
  A <- matrix(0, p, 4L)
  H <- matrix(0, d, 4L)
  C <- matrix(0, n, 4L)
  weights <- numeric(4L)
  selected <- matrix(NA_real_, 4L, 10L)
  records <- list()
  fractions <- c(0, 10^seq(-4, log10(.99), length.out = 60L), 1.01)
  for (r in seq_len(4L)) {
    message("Sparse CP (R), component ", r, " of 4")
    Xp <- matrix(aperm(array(Y, c(d, p, n)), c(2L, 1L, 3L)), nrow = p)
    Xt <- matrix(Y, nrow = d)
    energy <- sum(Y^2)
    starts <- lapply(seq_len(8L), function(q) {
      set.seed(710000L + 100L * r + q, kind = "Mersenne-Twister",
               normal.kind = "Inversion", sample.kind = "Rejection")
      init <- lapply(c(p, d, n), function(m) cp_unit(stats::rnorm(m)))
      cp_candidate(Xp, Xt, energy, numeric(3L), init, 1L)
    })
    anchor <- starts[[which.max(vapply(starts, function(z) z$weight, numeric(1L)))]]
    grids <- lapply(anchor$contractions, function(z) max(abs(z)) * fractions)
    lambda <- numeric(3L)
    for (sweep in seq_len(3L)) {
      previous <- lambda
      for (j in seq_len(3L)) {
        # Every trial starts at the best unpenalized solution for this component.
        rows <- matrix(NA_real_, length(fractions), 13L)
        best <- NULL
        for (q in seq_along(fractions)) {
          trial <- lambda
          trial[j] <- grids[[j]][q]
          f <- cp_candidate(Xp, Xt, energy, trial, anchor$factors, j)
          rows[q, ] <- c(r, sweep, j, q, trial, f$bic, f$nonzeros, f$delta, f$weight)
          if (is.null(best) || f$bic < best$bic) best <- f
        }
        records[[length(records) + 1L]] <- rows
        lambda <- best$lambda
      }
      if (all(lambda == previous)) break
    }
    A[, r] <- best$factors[[1L]]
    H[, r] <- best$factors[[2L]]
    C[, r] <- best$factors[[3L]]
    weights[r] <- best$weight
    selected[r, ] <- c(r, lambda, best$nonzeros, best$delta, sweep, best$weight)
    Y <- Y - tcrossprod(as.vector(tcrossprod(H[, r], A[, r])), weights[r] * C[, r])
    # Verify the selected BIC directly against the deflated residual.
    bic <- log(sum(Y^2) / length(Y)) + log(length(Y)) / length(Y) * sum(C[, r] != 0)
    stopifnot(abs(bic - best$bic) < 1e-10)
  }
  sparse_result(A, H, C, weights, selected, do.call(rbind, records))
}

# Sparse CP on feature-wise PACE imputations. Each run uses a fresh work directory.
pace_fill_na <- function(data) {
  if (!requireNamespace("fdapace", quietly = TRUE)) stop("Install the R package fdapace.")
  n <- length(data$X)
  tt <- data$time
  stopifnot(n == 100L, length(tt) == 40L, all(lengths(data$X) == data$p))
  options_fpca <- list(dataType = "Sparse", methodXi = "CE", FVEthreshold = .99,
                       nRegGrid = 40L, plot = FALSE, methodSelectK = "FVE", kernel = "epan")
  # Each column is a subject. Time varies fastest within a feature, as in the MATLAB input.
  filled <- matrix(NA_real_, nrow = data$p * length(tt), ncol = n)
  counts <- integer(data$p)
  for (j in seq_len(data$p)) {
    block <- do.call(rbind, lapply(data$X, function(subject) subject[[j]]))
    observed <- !is.na(block)
    y <- lapply(seq_len(n), function(i) block[i, observed[i, ]])
    t_obs <- lapply(seq_len(n), function(i) tt[observed[i, ]])
    set.seed(10000L + j)
    fit <- tryCatch(fdapace::FPCA(y, t_obs, optns = options_fpca),
                    error = function(e) stop("PACE failed at feature ", j, ". ", conditionMessage(e)))
    counts[j] <- ncol(fit$phi)
    curves <- stats::fitted(fit)
    pred <- t(vapply(seq_len(n), function(i) {
      stats::approx(fit$workGrid, curves[i, ], xout = tt, rule = 2)$y
    }, numeric(40L)))
    pred[observed] <- block[observed]
    stopifnot(all(is.finite(pred)), identical(as.double(pred[observed]), as.double(block[observed])))
    filled[(j - 1L) * 40L + seq_len(40L), ] <- t(pred)
  }
  list(input = filled, components = counts, options = options_fpca)
}

prepare_sparse_solver <- function(method_dir, work_dir) {
  archive <- file.path(method_dir, "vendor", "tensor_toolbox-v3.8.tar.gz")
  if (unname(tools::md5sum(archive)) != "62345b1577b7efb59f57fc42ea227cd7")
    stop("The Tensor Toolbox archive is missing or has changed.")
  files <- c(file.path(method_dir, "matlab", c("run_sparse_cp.m", "allen_candidate.m")),
             file.path(method_dir, "vendor", c("sparse_cp_bic.m", "soft_thr.m")))
  if (!all(file.copy(files, work_dir, overwrite = FALSE))) stop("Use a fresh work directory.")
  utils::untar(archive, exdir = work_dir)
  if (!file.exists(file.path(work_dir, "tensor_toolbox-v3.8", "@tensor", "tensor.m")))
    stop("Tensor Toolbox extraction failed.")
}

read_sparse_fit <- function(work_dir, p) {
  read_matrix <- function(name, n, m) {
    values <- as.matrix(utils::read.csv(file.path(work_dir, paste0(name, ".csv")),
                                        header = FALSE, colClasses = "numeric"))
    stopifnot(nrow(values) == n, ncol(values) == m, all(is.finite(values)))
    unname(values)
  }
  A <- read_matrix("feature", p, 4L)
  H <- read_matrix("time", 40L, 4L)
  C <- read_matrix("subject", 100L, 4L)
  weights <- as.numeric(read_matrix("weights", 4L, 1L))
  selected <- read_matrix("selected", 4L, 10L)
  search <- as.matrix(utils::read.csv(file.path(work_dir, "search.csv"),
                                      header = FALSE, colClasses = "numeric"))
  out <- sparse_result(A, H, C, weights, selected, unname(search))
  out$fit$matlab <- readLines(file.path(work_dir, "matlab_version.txt"), n = 1L)
  out
}

sparse_result <- function(A, H, C, weights, selected, search) {
  colnames(selected) <- c("rank", "lambda_feature", "lambda_time", "lambda_subject",
                          "n_features", "n_times", "n_subjects", "fixed_point_delta",
                          "sweeps", "weight")
  colnames(search) <- c("rank", "sweep", "mode", "grid_index", "lambda_feature",
                        "lambda_time", "lambda_subject", "bic", "n_features", "n_times",
                        "n_subjects", "fixed_point_delta", "weight")
  stopifnot(all(weights >= 0), all(selected[, 1] == 1:4), all(selected[, 10] == weights),
            all(colSums(A != 0) == selected[, 5]), all(colSums(H != 0) == selected[, 6]),
            all(colSums(C != 0) == selected[, 7]), all(is.finite(search)),
            nrow(search) == 62L * 3L * sum(selected[, 9]))
  # Preserve the four component slots, including zero solutions. Score the factor products.
  clusters <- lapply(seq_len(4L), function(k) {
    loading <- outer(H[, k], A[, k])
    list(subject = which(C[, k] != 0), feature = which(colSums(loading != 0) > 0),
         points = which(as.vector(loading) != 0))
  })
  list(clusters = clusters, fit = list(feature = A, time = H, subject = C, weights = weights,
                                       selected = selected, search = search))
}

fit_Sparse_CP <- function(data, method_dir, work_dir) {
  backend <- tolower(Sys.getenv("SPARSE_CP_BACKEND", "auto"))
  if (!backend %in% c("auto", "matlab", "r")) stop("SPARSE_CP_BACKEND must be auto, matlab or r.")
  matlab <- Sys.getenv("MATLAB_BIN", "matlab")
  if (!file.exists(matlab)) matlab <- unname(Sys.which(matlab))
  if (backend == "auto") backend <- if (nzchar(matlab)) "matlab" else "r"
  if (backend == "matlab" && !nzchar(matlab))
    stop("Put matlab on PATH, set MATLAB_BIN to its executable or select SPARSE_CP_BACKEND=r.")
  if (backend == "r") {
    message("Using the R Sparse CP implementation. Random starts can differ from MATLAB.")
  } else {
    message("Using the MATLAB Sparse CP implementation.")
    matlab <- normalizePath(matlab, mustWork = TRUE)
    work_dir <- normalizePath(work_dir, mustWork = TRUE)
    prepare_sparse_solver(method_dir, work_dir)
  }
  pace <- pace_fill_na(data)
  if (backend == "r") {
    out <- fit_sparse_r(pace$input, data$p)
  } else {
    writeBin(as.double(pace$input), file.path(work_dir, "input.bin"), size = 8L, endian = "little")
    command <- sprintf("run_sparse_cp(%d)", data$p)
    status <- system2(matlab, c("-singleCompThread", "-sd", shQuote(work_dir),
                                "-batch", shQuote(command)))
    if (status != 0L) stop("MATLAB Sparse CP failed. See the MATLAB output above.")
    out <- read_sparse_fit(work_dir, data$p)
  }
  out$fit$backend <- backend
  out$fit$pace <- list(mode = "fill_na_only", options = pace$options, components = pace$components,
                       fdapace = as.character(utils::packageVersion("fdapace")))
  out
}

# Read each dataset, fit Sparse CP, score the clusters and save the results.
run_Sparse_CP <- function(features, structures, missing_rates, seeds, data_folder) {
  root <- if (dir.exists("simulation data")) "." else ".."
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!interactive() && length(script) && script[1L] != "--file=-") {
    path <- gsub("~+~", " ", sub("^--file=", "", script[1L]), fixed = TRUE)
    if (basename(path) == "Sparse CP.R" && basename(dirname(normalizePath(path))) == "Sparse CP")
      root <- dirname(dirname(normalizePath(path)))
  }
  root <- normalizePath(root, mustWork = TRUE)
  method_dir <- file.path(root, "Sparse CP")
  if (!file.exists(file.path(method_dir, "Sparse CP.R")))
    stop("Set the working directory to simulation/ or simulation/Sparse CP/.")
  if (length(data_folder) != 1L || !data_folder %in% c("provided", "generated"))
    stop('Choose "provided" or "generated" for data_folder.')
  input_dir <- file.path(root, "simulation data", data_folder)
  output_dir <- file.path(root, "results", "Sparse CP")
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
      message("Sparse CP  ", i, "/", nrow(cases), "  ", case$key, "  ", data_folder)
      input_file <- file.path(input_dir, case$file)
      dataset <- readRDS(input_file)
      validate_case(dataset, case$key)

      # Reserve the true coefficients for scoring.
      observations <- as_method_data(dataset[setdiff(names(dataset), c("U", "V", "strengths"))])
      model <- fit_replicate(fit_Sparse_CP, observations, method_dir)
      metrics <- score_clusters("Sparse CP", dataset, model$clusters)
      save_result(output_dir, data_folder, case, model, metrics, checksums, input_file)
    }
  }, finally = {
    # Include any completed replicates if a longer run is interrupted.
    tables <- update_tables(output_dir)
  })
  invisible(tables)
}

# 3. Select this block and run it to write results/Sparse CP/ ----
if (sys.nframe() == 0L) {
  Sparse_CP_results <- run_Sparse_CP(features, structures, missing_rates, seeds, data_folder)
}
