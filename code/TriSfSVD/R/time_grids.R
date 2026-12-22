# Time coordinates are supplied explicitly; they are never inferred from values.
.validate_time_grid <- function(grid, label = "time_grid") {
  if (!is.numeric(grid) || !is.null(dim(grid)) || length(grid) < 1L ||
      any(!is.finite(grid))) {
    stop(label, " must be a nonempty finite numeric vector.", call. = FALSE)
  }
  if (any(diff(grid) <= 0)) {
    stop(label, " must be strictly increasing, without duplicate times.", call. = FALSE)
  }
  as.numeric(grid)
}

.normalize_time_grid <- function(X, time_grid = NULL) {
  if (!is.list(X) || !length(X) || !is.list(X[[1]]) || !length(X[[1]])) {
    stop("X must be a nonempty subject-by-feature nested list.", call. = FALSE)
  }
  p <- length(X[[1]])
  d <- vapply(X[[1]], length, integer(1))
  if (any(d < 1L)) stop("Every feature must have at least one grid point.", call. = FALSE)
  for (i in seq_along(X)) {
    if (!is.list(X[[i]]) || length(X[[i]]) != p) {
      stop("Every subject must contain the same number of features.", call. = FALSE)
    }
    for (j in seq_len(p)) {
      values <- X[[i]][[j]]
      if (!is.numeric(values) || !is.null(dim(values)) || any(is.infinite(values))) {
        stop(sprintf("X[[%d]][[%d]] must be numeric, with NA for missing values.", i, j), call. = FALSE)
      }
      if (length(values) != d[j]) {
        stop(sprintf("Feature %d must be aligned across subjects; use alignIrregularData() first.", j), call. = FALSE)
      }
    }
  }
  if (is.null(time_grid)) {
    time_grid <- lapply(d, seq_len)
  } else if (is.numeric(time_grid) && is.null(dim(time_grid))) {
    time_grid <- rep(list(time_grid), p)
  } else if (!is.list(time_grid) || length(time_grid) != p) {
    stop("time_grid must be NULL, one shared numeric grid, or one grid per feature.", call. = FALSE)
  }
  grids <- lapply(seq_len(p), function(j) {
    grid <- .validate_time_grid(time_grid[[j]], sprintf("time_grid[[%d]]", j))
    if (length(grid) != d[j]) {
      stop(sprintf("time_grid[[%d]] has length %d; feature %d has %d columns.",
                   j, length(grid), j, d[j]), call. = FALSE)
    }
    grid
  })
  names(grids) <- names(X[[1]])
  grids
}

.omega_for_feature <- function(Omega, j) {
  if (is.list(Omega)) Omega[[j]] else Omega
}

# Align raw observation times to each feature's sorted union of observed times.
# Input is subject -> feature -> numeric vector, for both X and times.
alignIrregularData <- function(X, times) {
  if (!is.list(X) || !length(X) || !is.list(X[[1]]) || !length(X[[1]]) ||
      !is.list(times) || length(times) != length(X)) {
    stop("X and times must be matching subject-by-feature nested lists.", call. = FALSE)
  }
  p <- length(X[[1]])
  for (i in seq_along(X)) {
    if (!is.list(X[[i]]) || length(X[[i]]) != p ||
        !is.list(times[[i]]) || length(times[[i]]) != p) {
      stop("X and times must contain the same features for every subject.", call. = FALSE)
    }
    for (j in seq_len(p)) {
      values <- X[[i]][[j]]
      tt <- times[[i]][[j]]
      if (!is.numeric(values) || !is.null(dim(values)) || any(is.infinite(values)) ||
          !is.numeric(tt) || !is.null(dim(tt)) || any(!is.finite(tt)) ||
          length(values) != length(tt)) {
        stop(sprintf("Invalid values or times for subject %d, feature %d.", i, j), call. = FALSE)
      }
      if (anyDuplicated(tt)) {
        stop(sprintf("Duplicate times for subject %d, feature %d; resolve repeated measurements before alignment.", i, j), call. = FALSE)
      }
    }
  }
  grids <- lapply(seq_len(p), function(j) {
    grid <- sort(unique(unlist(lapply(seq_along(X), function(i) {
      times[[i]][[j]][!is.na(X[[i]][[j]])]
    }), use.names = FALSE)))
    if (!length(grid)) {
      stop(sprintf("Feature %d has no observed values.", j), call. = FALSE)
    }
    as.numeric(grid)
  })
  names(grids) <- names(X[[1]])
  aligned <- lapply(seq_along(X), function(i) {
    row <- lapply(seq_len(p), function(j) {
      out <- rep(NA_real_, length(grids[[j]]))
      observed <- !is.na(X[[i]][[j]])
      positions <- match(times[[i]][[j]][observed], grids[[j]])
      out[positions] <- X[[i]][[j]][observed]
      out
    })
    names(row) <- names(X[[i]])
    row
  })
  names(aligned) <- names(X)
  list(X = aligned, time_grid = grids)
}
