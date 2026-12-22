standardize_eeg <- function(data) {
  channels <- seq_along(data[[1]])
  center <- vector("list", length(channels))
  weight <- numeric(length(channels))
  for (j in channels) {
    values <- vapply(data, function(x) x[[j]], numeric(256))
    center[[j]] <- rowMeans(values, na.rm = TRUE)
    variance <- apply(values, 1, var, na.rm = TRUE)
    weight[j] <- 1 / sqrt(mean(variance, na.rm = TRUE))
  }
  lapply(data, function(x) {
    lapply(channels, function(j) (x[[j]] - center[[j]]) * weight[j])
  })
}

summarize_fit <- function(fit) {
  data.frame(
    layer = seq_along(fit$results_list),
    singular_value = sapply(fit$results_list, function(z) as.numeric(z$s)),
    BIC = fit$BIC_score
  )
}
