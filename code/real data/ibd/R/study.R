summarize_fit <- function(fit) {
  data.frame(
    layer = seq_along(fit$results_list),
    singular_value = sapply(fit$results_list, function(z) as.numeric(z$s)),
    BIC = fit$BIC_score
  )
}
