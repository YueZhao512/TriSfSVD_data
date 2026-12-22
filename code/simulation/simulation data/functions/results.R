# Shared file handling for the individual method scripts.
check_inputs <- function(directory, cases) {
  if (!basename(directory) %in% c("provided", "generated"))
    stop('Set data_folder to "provided" or "generated".')
  paths <- file.path(directory, cases$file)
  missing <- !file.exists(paths)
  if (any(missing)) {
    hint <- if (basename(directory) == "generated")
      "Run simulation data/generate_data.R for the selected cases first." else
      "Check the contents of simulation data/provided/."
    stop("Missing ", sum(missing), " input(s), including ", paths[which(missing)[1]], ". ", hint)
  }
  invisible(TRUE)
}

# Resume the random stream immediately after the simulated observations were drawn.
# Give each fit its own temporary files and restore the reader's RNG on exit.
fit_replicate <- function(fit, observations, method_dir) {
  kind <- RNGkind()
  state <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  work <- tempfile("fit-")
  stopifnot(dir.create(work))
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (!is.null(state)) assign(".Random.seed", state, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
    unlink(work, recursive = TRUE)
  })
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  assign(".Random.seed", observations$rng, envir = .GlobalEnv)
  fit(observations, method_dir, work)
}

source_checksums <- function(root, method_dir) {
  functions_dir <- file.path(root, "simulation data", "functions")
  paths <- c(file.path(root, "simulation data", "generate_data.R"),
             list.files(functions_dir, pattern = "[.]R$", full.names = TRUE),
             list.files(method_dir, recursive = TRUE, full.names = TRUE,
                        pattern = "[.](R|cpp|m|jar|csv|gz)$"))
  setNames(unname(tools::md5sum(paths)), substring(paths, nchar(root) + 2L))
}

result_exists <- function(folder, input, key) {
  paths <- file.path(folder, input, paste0(key, c(".rds", ".csv")))
  present <- file.exists(paths)
  if (any(present) && !all(present))
    stop("Incomplete result for ", key, ". Inspect ", dirname(paths[1]), " before retrying.")
  if (all(present)) message("Keeping existing result for ", key, " (", input, ").")
  all(present)
}

save_result <- function(folder, input, case, model, metrics, checksums, input_file) {
  stopifnot(is.list(model), is.list(model$clusters), !is.null(model$fit), nrow(case) == 1L)
  info <- data.frame(method = basename(folder), case[c("key", "p", "structure", "missing_rate", "seed")],
                     input = input, estimated_clusters = length(model$clusters))
  model$scores <- cbind(info[rep(1L, nrow(metrics)), , drop = FALSE], metrics)
  rownames(model$scores) <- NULL
  model$input_md5 <- unname(tools::md5sum(input_file))
  model$source_md5 <- checksums
  model$r_version <- R.version.string
  model$packages <- vapply(sort(loadedNamespaces()),
                           function(pkg) as.character(utils::packageVersion(pkg)), character(1))
  dest <- file.path(folder, input)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path(dest, paste0(case$key, c(".rds", ".csv")))
  tmp <- c(tempfile(tmpdir = dest), tempfile(tmpdir = dest))
  on.exit(unlink(tmp))
  saveRDS(model, tmp[1])
  utils::write.csv(model$scores, tmp[2], row.names = FALSE)
  stopifnot(!any(file.exists(paths)), all(file.rename(tmp, paths)))
  print(model$scores[c("level", "fscore", "legacy_rule_fscore")], row.names = FALSE)
  invisible(model$scores)
}

summarize_scores <- function(scores) {
  group <- c("method", "p", "structure", "missing_rate", "input", "level")
  key <- do.call(paste, unname(scores[group]))
  sets <- split(scores, factor(key, levels = unique(key)))
  rows <- lapply(sets, function(x) {
    stopifnot(!anyDuplicated(x$seed))
    data.frame(x[1L, group, drop = FALSE], n = nrow(x),
               mean_fscore = mean(x$fscore), sd_fscore = stats::sd(x$fscore),
               median_fscore = stats::median(x$fscore),
               mean_legacy_rule_fscore = mean(x$legacy_rule_fscore))
  })
  tab <- do.call(rbind, rows)
  rownames(tab) <- NULL
  tab
}

# Rebuild the three method tables from completed replicates, including earlier runs.
# Store the two input folders as separate groups even when their seed numbers coincide.
update_tables <- function(folder) {
  files <- list.files(file.path(folder, c("provided", "generated")),
                      pattern = "^p[0-9]+_(non)?overlap_mr[46]0_rep[0-9]{3}[.]csv$",
                      full.names = TRUE)
  if (!length(files)) return(invisible(NULL))
  scores <- do.call(rbind, lapply(files, function(path) {
    x <- utils::read.csv(path, stringsAsFactors = FALSE)
    stopifnot(nrow(x) > 0L, all(x$method == basename(folder)),
              all(x$input == basename(dirname(path))), all(paste0(x$key, ".csv") == basename(path)),
              file.exists(sub("[.]csv$", ".rds", path)))
    x
  }))
  stopifnot(!anyDuplicated(scores[c("input", "key", "level")]))
  settings <- unique(scores[c("method", "input", "key", "p", "structure", "missing_rate", "seed")])
  summary_table <- summarize_scores(scores)
  write_table <- function(x, name) {
    tmp <- tempfile(tmpdir = folder)
    on.exit(unlink(tmp))
    utils::write.csv(x, tmp, row.names = FALSE)
    if (!file.rename(tmp, file.path(folder, name))) stop("Close ", name, " and try again.")
  }
  write_table(settings, "settings.csv")
  write_table(summary_table, "summary.csv")
  write_table(scores, "scores.csv")
  message("Scores saved in ", file.path(folder, "scores.csv"))
  invisible(list(folder = folder, scores = scores, summary = summary_table))
}

check_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing))
    stop("Install the following R packages first. Run install.packages(c(",
         paste(shQuote(missing, type = "cmd"), collapse = ", "), "))")
}
