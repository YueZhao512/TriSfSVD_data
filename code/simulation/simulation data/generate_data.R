# Optional regeneration of simulation inputs using base R.
# Work in "simulation" or "simulation data". Run sections 1 to 3 in order.
# The final section writes only to "simulation data/generated".

# 1. Choose the cases to generate ----
# The defaults generate one dataset. Use all four alternatives for 1,200.
features <- 60L          # c(60L, 200L, 1000L)
structures <- "overlap"  # c("nonoverlap", "overlap")
missing_rates <- 0.4     # c(0.4, 0.6)
seeds <- 1L              # 1:100

# 2. Define the data generator and file writers ----
generate_U_with_list <- function(n, non_zero_list, overlap_level = 2, global_normalize = TRUE) {
  r <- length(non_zero_list)
  U <- matrix(0, nrow = n, ncol = r)

  for (k in seq_len(r)) {
    rows_k <- non_zero_list[[k]]
    U[rows_k, k] <- rnorm(length(rows_k), mean = 1, sd = 0.3)
  }

  for (j in 1:(r - 1)) {
    for (k in (j + 1):r) {
      overlap_jk <- intersect(non_zero_list[[j]], non_zero_list[[k]])
      if (length(overlap_jk) > 1) {
        dot_val <- sum(U[overlap_jk, j] * U[overlap_jk, k])
        denom <- sum(U[overlap_jk, j]^2)
        if (abs(denom) > 1e-12) {
          alpha <- dot_val / denom
          U[overlap_jk, k] <- U[overlap_jk, k] - alpha * U[overlap_jk, j]
        }

        mean_j <- mean(abs(U[overlap_jk, j]))
        mean_k <- mean(abs(U[overlap_jk, k]))
        target_scale <- max(mean_j, mean_k, overlap_level)
        norm_j <- sqrt(sum(U[overlap_jk, j]^2))
        norm_k <- sqrt(sum(U[overlap_jk, k]^2))
        if (norm_j > 1e-12) {
          U[overlap_jk, j] <- U[overlap_jk, j] * (target_scale / norm_j)
        }
        if (norm_k > 1e-12) {
          U[overlap_jk, k] <- U[overlap_jk, k] * (target_scale / norm_k)
        }
      }
    }
  }

  if (global_normalize) {
    for (k in seq_len(r)) {
      normk <- sqrt(sum(U[, k]^2))
      if (normk > 1e-12) {
        U[, k] <- U[, k] / normk
      }
    }
  }

  U
}

assign_vector_list <- function(mat, row, j, value_list, d) {
  for (i in seq_along(j)) {
    j_val <- j[i]
    start_col <- (j_val - 1) * d + 1
    end_col <- j_val * d
    idx <- ((i - 1) %% length(value_list)) + 1
    mat[row, start_col:end_col] <- value_list[[idx]]
  }
  mat
}

make_basis_lists <- function(d) {
  d1 <- rep(d / 2, 2)
  d2 <- rep(d, 1)
  t1 <- lapply(seq_along(d1), function(i) {
    vec <- numeric(sum(d1))
    start <- if (i == 1) 1 else sum(d1[1:(i - 1)]) + 1
    vec[start:(start + d1[i] - 1)] <- seq(0, 1, length.out = d1[i])
    vec
  })
  t2 <- lapply(seq_along(d2), function(i) {
    vec <- numeric(sum(d2))
    start <- if (i == 1) 1 else sum(d2[1:(i - 1)]) + 1
    vec[start:(start + d2[i] - 1)] <- seq(0, 1, length.out = d2[i])
    vec
  })

  s <- vector("list", 5)
  c_basis <- vector("list", 5)
  for (i in 1:5) {
    k <- ceiling(i / 2)
    if (i %% 2 == 1) {
      if (i == 3) {
        s[[i]] <- sin(k * pi * t1[[2]])
        c_basis[[i]] <- sin(k * pi * t1[[1]])
      } else {
        s[[i]] <- sin(k * pi * t1[[1]])
        c_basis[[i]] <- sin(k * pi * t1[[2]])
      }
    } else {
      c_basis[[i]] <- cos(k * pi * t2[[1]])
      s[[i]] <- sin(k * pi * t2[[1]])
    }
  }
  list(s = s, c = c_basis)
}

build_V <- function(p, d, structure, s, c_basis) {
  V <- matrix(0, nrow = 4, ncol = p * d)

  if (p == 60) {
    V <- assign_vector_list(V, 1, 1:5, s, d)
    V <- assign_vector_list(V, 2, 6:10, s, d)
    V <- assign_vector_list(V, 3, 11:15, s, d)
    V <- assign_vector_list(V, 4, 16:20, s, d)
    V <- assign_vector_list(V, 1, 21:25, s, d)
    V <- assign_vector_list(V, 2, 26:30, s, d)
    if (structure == "overlap") {
      V <- assign_vector_list(V, 1, 31:35, s, d)
      V <- assign_vector_list(V, 2, 36:40, s, d)
      V <- assign_vector_list(V, 3, 31:35, c_basis, d)
      V <- assign_vector_list(V, 4, 36:40, c_basis, d)
    } else {
      V <- assign_vector_list(V, 3, 31:35, s, d)
      V <- assign_vector_list(V, 4, 36:40, s, d)
    }
  } else if (p == 200) {
    V <- assign_vector_list(V, 1, 1:20, s, d)
    V <- assign_vector_list(V, 2, 21:40, s, d)
    V <- assign_vector_list(V, 3, 41:60, s, d)
    V <- assign_vector_list(V, 4, 61:80, s, d)
    V <- assign_vector_list(V, 1, 81:95, s, d)
    V <- assign_vector_list(V, 2, 96:110, s, d)
    if (structure == "overlap") {
      V <- assign_vector_list(V, 1, 111:125, s, d)
      V <- assign_vector_list(V, 2, 126:140, s, d)
      V <- assign_vector_list(V, 3, 111:125, c_basis, d)
      V <- assign_vector_list(V, 4, 126:140, c_basis, d)
    } else {
      V <- assign_vector_list(V, 3, 111:125, s, d)
      V <- assign_vector_list(V, 4, 126:140, s, d)
    }
  } else if (p == 1000) {
    V <- assign_vector_list(V, 1, 1:100, s, d)
    V <- assign_vector_list(V, 2, 101:200, s, d)
    V <- assign_vector_list(V, 3, 201:300, s, d)
    V <- assign_vector_list(V, 4, 301:400, s, d)
    V <- assign_vector_list(V, 1, 401:475, s, d)
    V <- assign_vector_list(V, 2, 476:550, s, d)
    if (structure == "overlap") {
      V <- assign_vector_list(V, 1, 551:625, s, d)
      V <- assign_vector_list(V, 2, 626:700, s, d)
      V <- assign_vector_list(V, 3, 551:625, c_basis, d)
      V <- assign_vector_list(V, 4, 626:700, c_basis, d)
    } else {
      V <- assign_vector_list(V, 3, 551:625, s, d)
      V <- assign_vector_list(V, 4, 626:700, s, d)
    }
  } else {
    stop("unsupported p")
  }

  V
}

# A curve for subject i and feature j occupies columns 40*(j-1) + 1:40.
# Record the RNG *after* sampling missing observations, so stochastic fitting
# starts from the same state with either an RDS or freshly generated input.
generate_case <- function(p=60L, structure="nonoverlap", missing_rate=0.4, seed=1L) {
  key <- case_key(p,structure,missing_rate,seed)
  p <- as.integer(p)
  seed <- as.integer(seed)
  n <- 100L
  d <- 40L
  old_kind <- RNGkind()
  old_state <- get0(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  on.exit({
    do.call(RNGkind,as.list(old_kind))
    if (!is.null(old_state)) assign(".Random.seed",old_state,envir=.GlobalEnv)
    else if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE))
      rm(".Random.seed", envir=.GlobalEnv)
  })
  set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  subjects <- if(structure=="overlap") list(1:40,36:70,66:90,86:100) else
    list(1:25,26:50,51:75,76:100)
  U <- generate_U_with_list(n,subjects,overlap_level=3)
  bases <- make_basis_lists(d)
  V <- build_V(p,d,structure,bases$s,bases$c)
  strengths <- c(10,8,6,4)
  X <- U %*% diag(strengths) %*% V + matrix(rnorm(n*p*d,sd=0.5),nrow=n)
  # Sample without replacement in subject-major, feature-minor order.
  count <- as.integer(round(d*missing_rate))
  offsets <- rep.int((seq_len(p)-1L)*d,n)
  miss <- vapply(seq_along(offsets), function(i) sample.int(d,count), integer(count))
  idx <- rep(seq_len(n),each=p*count) + n*(as.vector(miss)-1L+rep(offsets,each=count))
  X[idx] <- NA_real_
  list(key=key,p=p,structure=structure,missing_rate=missing_rate,seed=seed,
       n=n,d=d,time=seq(0,1,length.out=d),strengths=strengths,
       X=X,U=U,V=V,rng=get(".Random.seed", envir=.GlobalEnv))
}

# Saving uses lossless gzip compression. Existing inputs are never overwritten.
save_case <- function(z, directory) {
  file <- file.path(directory,case_file(z$key))
  if (file.exists(file)) stop("Output already exists at ",file)
  dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
  temp <- tempfile("case-",tmpdir=dirname(file))
  on.exit(unlink(temp),add=TRUE)
  con <- gzfile(temp,"wb",compression=1)
  tryCatch(saveRDS(z,con,version=3),finally=close(con))
  stopifnot(identical(z,readRDS(temp)), !file.exists(file),file.rename(temp,file))
  invisible(file)
}

# Keep previous cases in the index when adding another batch.
update_manifest <- function(rows, directory) {
  path <- file.path(directory, "manifest.csv")
  if (file.exists(path)) {
    previous <- utils::read.csv(path, stringsAsFactors = FALSE)
    stopifnot(identical(names(previous), names(rows)), !anyDuplicated(previous$key))
    rows <- rbind(previous[!previous$key %in% rows$key, , drop = FALSE], rows)
  }
  rows <- rows[order(rows$p, rows$structure, rows$missing_rate, rows$seed), ]
  temp <- tempfile("manifest-", tmpdir = directory)
  on.exit(unlink(temp))
  utils::write.csv(rows, temp, row.names = FALSE)
  if (!file.rename(temp, path)) stop("Could not update ", path)
}

write_inputs <- function(rows, directory) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(directory)) stop("Cannot create ", directory)
  rows$size <- NA_real_
  rows$md5 <- NA_character_
  # Index completed files even if generation stops partway through a batch.
  on.exit({
    done <- !is.na(rows$md5)
    if (any(done)) update_manifest(rows[done, , drop = FALSE], directory)
  })

  created <- 0L
  for (i in seq_len(nrow(rows))) {
    r <- rows[i, ]
    z <- generate_case(r$p, r$structure, r$missing_rate, r$seed)
    validate_case(z, r$key)
    file <- file.path(directory, r$file)
    if (file.exists(file)) {
      if (!identical(z, readRDS(file)))
        stop("Existing data differ from the selected simulation. Check ", file)
    } else {
      save_case(z, directory)
      created <- created + 1L
    }
    rows$size[i] <- file.size(file)
    rows$md5[i] <- unname(tools::md5sum(file))
    if (i %% 25L == 0L) message("Completed ", i, " of ", nrow(rows))
  }
  message("Created ", created, " and verified ", nrow(rows) - created,
          " existing dataset(s) in ", normalizePath(directory))
  invisible(rows)
}

# 3. Select this block and run it to create the files ----
# In a method script, use data_folder <- "generated" to read these files.
if (sys.nframe() == 0L) {
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  data_dir <- if (!interactive() && length(script) && script[1L] != "--file=-") {
    path <- gsub("~+~", " ", sub("^--file=", "", script[1L]), fixed = TRUE)
    dirname(normalizePath(path, mustWork = TRUE))
  } else if (dir.exists("simulation data")) {
    "simulation data"
  } else {
    "."
  }
  helper <- file.path(data_dir, "functions", "data.R")
  if (!file.exists(helper)) stop('Work in the "simulation" or "simulation data" folder.')
  sys.source(helper, envir = environment())
  cases <- select_cases(features, structures, missing_rates, seeds)
  write_inputs(cases, file.path(data_dir, "generated"))
}
