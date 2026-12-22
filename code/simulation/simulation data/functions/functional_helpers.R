# Preprocessing shared by MFPCA-Kmean, funCC and funLBM.
# All three use four multivariate components with one uFPCA expansion per feature.
functional_pca <- function(data, packages = character()) {
  required <- c("funData", "MFPCA", "fdapace", packages)
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Please install ", paste(missing, collapse = ", "), ".")

  X <- data$X
  grid <- data$time
  stopifnot(length(X) == 100L, all(lengths(X) == data$p), length(grid) == 40L,
            is.integer(data$rng), length(data$rng) > 1L)
  # Package initialization can advance the RNG. Resume exactly where generation ended.
  assign(".Random.seed", data$rng, envir = .GlobalEnv)

  curves <- lapply(seq_len(data$p), function(j) {
    values <- lapply(X, function(x) as.numeric(x[[j]]))
    times <- lapply(values, function(v) grid[!is.na(v)])
    observed <- lapply(values, function(v) v[!is.na(v)])
    funData::as.funData(funData::irregFunData(argvals = times, X = observed))
  })
  multi <- do.call(funData::multiFunData, curves)
  expansions <- replicate(length(multi), list(type = "uFPCA"), simplify = FALSE)
  MFPCA::MFPCA(multi, M = 4L, uniExpansions = expansions, fit = TRUE)
}

# Reconstruct full curves from the MFPCA fit in subject x feature x time order.
functional_array <- function(model) {
  blocks <- lapply(seq_along(model$fit), function(j) model$fit[[j]]@X)
  x <- aperm(simplify2array(blocks), c(1, 3, 2))
  stopifnot(all(is.finite(x)))
  x
}
