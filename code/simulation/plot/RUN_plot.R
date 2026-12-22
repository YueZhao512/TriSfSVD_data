# Figure 1. Work in simulation/ or simulation/plot/ and run the two sections in order.

# 1. Choose the scores -----------------------------------------------------
data_source <- "provided"    # "provided" reads the supplied workbook. "results" reads results/<method>/scores.csv.

# These two settings apply only when data_source is "results".
data_folder <- "provided"    # Use "generated" for methods fitted to data you regenerated.
score_column <- "legacy_rule_fscore"   # Use "fscore" for the common scoring rule.

# 2. Read the scores and draw the figure -----------------------------------
# Select and run this entire block in R, or run Rscript plot/RUN_plot.R from simulation/.
if (sys.nframe() == 0L) {
  plot_dir <- if (file.exists("plot_functions.R")) "." else "plot"
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!interactive() && length(script) && script[1L] != "--file=-") {
    path <- gsub("~+~", " ", sub("^--file=", "", script[1L]), fixed = TRUE)
    if (basename(path) == "RUN_plot.R" && basename(dirname(normalizePath(path))) == "plot")
      plot_dir <- dirname(normalizePath(path))
  }
  if (!file.exists(file.path(plot_dir, "plot_functions.R")))
    stop("Set the working directory to simulation/ or simulation/plot/.")
  plot_dir <- normalizePath(plot_dir)
  root <- dirname(plot_dir)
  source(file.path(plot_dir, "plot_functions.R"), local = TRUE)
  check_plot_packages()

  if (data_source == "provided") {
    workbook <- file.path(root, "provided results", "Figure1_plot_data.xlsx")
    plot_data <- read_plot_data(workbook)
    output_dir <- new_plot_folder(plot_dir, "provided")
  } else if (data_source == "results") {
    # Combine completed scores, export the plotting table, then plot from Excel.
    rows <- read_method_scores(file.path(root, "results"), data_folder, score_column)
    output_dir <- new_plot_folder(plot_dir, paste0("results_", data_folder))
    workbook <- save_plot_data(rows, output_dir)
    plot_data <- read_plot_data(workbook)
    if (!isTRUE(all.equal(rows, plot_data, tolerance = 1e-12, check.attributes = FALSE)))
      stop("The Excel data do not match the selected scores.")
  } else {
    stop('Choose "provided" or "results" for data_source.')
  }

  message("Plotting ", nrow(plot_data), " scores from ", workbook)
  files <- draw_figure(plot_data, output_dir)
  message("Finished. Open ", files[["pdf"]])
}
