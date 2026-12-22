# Input selection and conversion for RUN_plot.R.
check_plot_packages <- function() {
  pkgs <- c("openxlsx", "ggplot2", "cowplot")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Run install.packages(c(",
    paste(shQuote(missing, type = "cmd"), collapse = ", "), ")) in R and run the plotting section again.")
}

method_colors <- c("Tri-SfSVD" = "#F8766D", "Sparse CP" = "#A65628",
               "MFPCA-Kmean" = "#CD9600", "FPCA-BC" = "#619CFF",
               "TriCluster" = "#00BE67", "funLBM" = "#C77CFF", "funCC" = "#00BFC4")

new_plot_folder <- function(here, label) {
  parent <- file.path(here, "output")
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(parent)) stop("Cannot create ", parent)
  base <- file.path(parent, paste0(label, "_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  for (i in 0:999) {
    path <- if (i == 0L) base else paste0(base, "_", i)
    if (dir.create(path, showWarnings = FALSE)) return(path)
    if (!file.exists(path)) stop("Cannot create a new folder in ", parent)
  }
  stop("Please retry in a few seconds.")
}

metric_name <- function(type, structure) {
  paste0(ifelse(type == "Sample", "U", type), "_",
         ifelse(structure == "overlap", "Overlap", "NonOverlap"))
}

validate_plot_data <- function(x) {
  fields <- c("score_type", "feature", "overlap_true", "missing", "metric", "score",
              "method", "replicate_id", "source")
  if (!identical(names(x), fields) || !nrow(x) || anyNA(x)) stop("Invalid plot table or missing entries.")
  if (!all(x$method %in% names(method_colors))) stop("Unknown method in the plot data.")
  if (!is.numeric(x$score) || any(!is.finite(x$score)) || any(x$score < 0 | x$score > 1))
    stop("Scores must be numeric and between zero and one.")
  if (!all(x$feature %in% c(60, 200, 1000)) || !all(x$missing %in% c(0.4, 0.6)) ||
      !all(x$overlap_true %in% c("nonoverlap", "overlap")) ||
      !all(x$replicate_id %in% 1:100) ||
      !all(x$score_type %in% c("Sample", "Bicluster", "Tricluster")) ||
      !all(x$metric == metric_name(x$score_type, x$overlap_true)))
    stop("Unrecognized design, replicate or evaluation level.")
  id <- c("score_type", "feature", "overlap_true", "missing", "method", "replicate_id")
  if (anyDuplicated(x[id])) stop("Duplicate plot rows for the same method, case, level and replicate.")
  invisible(x)
}

# Read only the cumulative score table in each method folder.
read_method_scores <- function(results, data_folder, score_column) {
  if (!data_folder %in% c("provided", "generated"))
    stop('Choose "provided" or "generated" for data_folder.')
  if (!score_column %in% c("fscore", "legacy_rule_fscore"))
    stop("Choose fscore or legacy_rule_fscore.")
  dirs <- list.dirs(results, recursive = FALSE)
  dirs <- dirs[file.exists(file.path(dirs, "scores.csv"))]
  unknown <- setdiff(basename(dirs), names(method_colors))
  if (length(unknown)) stop("Unknown method folder in results/ — ", paste(unknown, collapse = ", "))

  read_one <- function(directory) {
    path <- file.path(directory, "scores.csv")
    x <- utils::read.csv(path, stringsAsFactors = FALSE)
    fields <- c("method", "key", "p", "structure", "missing_rate", "seed", "input", "level")
    if (!all(c(fields, score_column) %in% names(x)) || anyNA(x[fields]))
      stop("Missing columns or identifiers in ", path)
    if (!all(x$method == basename(directory))) stop("Method and folder names disagree in ", path)
    if (!all(x$input %in% c("provided", "generated"))) stop("Unknown data folder in ", path)
    x <- x[x$input == data_folder, c(fields, score_column), drop = FALSE]
    if (!nrow(x)) return(NULL)
    if (anyDuplicated(x[c("key", "level")])) stop("Duplicate scores in ", path)
    if (!all(x$level %in% c("sample", "feature", "subinterval", "bicluster", "tricluster")))
      stop("Unknown score level in ", path)
    if (!setequal(x$key, x$key[x$level == "sample"])) stop("Missing sample scores in ", path)
    expected <- with(x, sprintf("p%d_%s_mr%02d_rep%03d", p, structure, round(100 * missing_rate), seed))
    if (!all(x$key == expected)) stop("Inconsistent case identifiers in ", path)
    message("Reading ", path, " for input ", data_folder)
    x
  }

  scores <- do.call(rbind, lapply(dirs, read_one))
  if (is.null(scores)) stop("No scores for input '", data_folder,
                            "'. Run a method first or select data_source = 'provided'.")
  types <- c(sample = "Sample", bicluster = "Bicluster", tricluster = "Tricluster")
  x <- scores[scores$level %in% names(types), , drop = FALSE]
  level <- unname(types[x$level])
  out <- data.frame(score_type = level, feature = x$p, overlap_true = x$structure,
                    missing = x$missing_rate, metric = metric_name(level, x$structure),
                    score = x[[score_column]], method = x$method, replicate_id = x$seed,
                    source = paste("results", data_folder, score_column, sep = " / "),
                    stringsAsFactors = FALSE)
  validate_plot_data(out)
  out
}

save_plot_data <- function(x, directory) {
  # Create a flat table with the same column names and order as the supplied workbook.
  path <- file.path(directory, "Figure1_plot_data.xlsx")
  wb <- openxlsx::createWorkbook(creator = "Simulation study")
  sheet <- "Plot data"
  openxlsx::addWorksheet(wb, sheet, gridLines = FALSE)
  header <- openxlsx::createStyle(fgFill = "#24486B", fontColour = "#FFFFFF",
                                 textDecoration = "bold", halign = "center", valign = "center")
  openxlsx::writeDataTable(wb, sheet, x, tableName = "Figure1Scores",
                           headerStyle = header, tableStyle = "TableStyleLight9")
  openxlsx::freezePane(wb, sheet, firstRow = TRUE)
  openxlsx::setRowHeights(wb, sheet, rows = 1, heights = 25)
  openxlsx::setColWidths(wb, sheet, cols = 1:9, widths = c(17, 13, 19, 14, 30, 16, 19, 18, 52))
  openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0%"),
                     rows = seq_len(nrow(x)) + 1L, cols = 4, gridExpand = TRUE)
  openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0.000000"),
                     rows = seq_len(nrow(x)) + 1L, cols = 6, gridExpand = TRUE)
  openxlsx::saveWorkbook(wb, path, overwrite = FALSE)
  utils::write.csv(x, file.path(directory, "Figure1_plot_data.csv"), row.names = FALSE)
  path
}

read_plot_data <- function(path) {
  if (!file.exists(path)) stop("Cannot find ", path)
  rows <- openxlsx::read.xlsx(path, sheet = "Plot data", check.names = FALSE)
  validate_plot_data(rows)
  rows
}

# Draw the available panels in manuscript order. A single replicate is a point.
draw_figure <- function(data, directory) {
  palette <- method_colors
  captions <- c(Sample = "(a) Sample cluster", Bicluster = "(b) Bicluster",
                Tricluster = "(c) Tricluster")
  types <- intersect(names(captions), as.character(data$score_type))
  if (!length(types)) stop("No sample, bicluster or tricluster scores to plot.")
  if (!dir.exists(directory)) dir.create(directory, recursive = TRUE)
  panels <- setNames(file.path(directory, paste0(types, "_fscore.pdf")), types)
  outputs <- c(panels, pdf = file.path(directory, "Figure1.pdf"),
               png = file.path(directory, "Figure1.png"))
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

  make_panel <- function(type) {
    d <- data[data$score_type == type, , drop = FALSE]
    methods <- intersect(names(palette), d$method)
    d$method <- factor(d$method, levels = methods)
    d$feature <- droplevels(factor(d$feature, levels = c("60", "200", "1000")))
    d$panel <- factor(d$overlap_true, levels = c("nonoverlap", "overlap"),
                      labels = c("Nonoverlap Case", "Overlap Case"))
    d$rate <- factor(d$missing, levels = c(0.4, 0.6),
                     labels = c("Missing Rate: 0.4", "Missing Rate: 0.6"))
    group <- interaction(d$method, d$feature, d$panel, d$rate, drop = TRUE)
    d$single <- as.numeric(stats::ave(d$score, group, FUN = length) == 1)
    dodge <- ggplot2::position_dodge(width = .8)
    graph <- ggplot2::ggplot(d, ggplot2::aes(x = feature, y = score, fill = method))
    if (any(d$single == 0)) {
      graph <- graph + ggplot2::geom_boxplot(
        ggplot2::aes(group = interaction(feature, method)), position = dodge,
        fatten = .5, width = .8, outlier.size = .1, linewidth = 1.5)
    }
    if (any(d$single == 1)) {
      # Retain all groups for consistent horizontal offsets in mixed-size runs.
      graph <- graph + ggplot2::geom_point(
        ggplot2::aes(group = interaction(feature, method), alpha = single),
        shape = 21, size = 9, stroke = 1.6, position = dodge, show.legend = all(d$single == 1)) +
        ggplot2::scale_alpha_identity()
      if (all(d$single == 1) && length(methods) == 1L) {
        graph <- graph + ggplot2::geom_text(
          ggplot2::aes(label = sprintf("%.4f", score), vjust = ifelse(score > .85, 1.8, -.9)),
          size = 12, show.legend = FALSE)
      }
    }
    graph <- graph + ggplot2::facet_grid(panel ~ rate)
    if (nlevels(d$feature) > 1L) {
      graph <- graph + ggplot2::geom_vline(xintercept = seq_len(nlevels(d$feature) - 1L) + .5,
                                          linetype = "dashed", color = "black", linewidth = .3)
    }
    graph + ggplot2::scale_y_continuous(limits = c(0, 1)) +
      ggplot2::scale_fill_manual(values = palette[methods], limits = methods, drop = FALSE) +
      ggplot2::labs(x = NULL, y = NULL, fill = "", title = "") +
      ggplot2::theme_gray() +
      ggplot2::theme(
        legend.key.size = grid::unit(2, "cm"),
        axis.title.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(size = 40, face = "bold"),
        axis.title.y = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_text(size = 40, face = "bold"),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.title = ggplot2::element_text(size = 60),
        legend.text = ggplot2::element_text(size = if (type == "Sample") 44 else 60),
        strip.text.x = ggplot2::element_text(size = 40),
        strip.text.y = ggplot2::element_text(size = 40),
        strip.placement = "outside", panel.spacing = grid::unit(1, "lines"),
        plot.title = ggplot2::element_text(hjust = .5, size = ggplot2::rel(1.5), face = "bold")) +
      ggplot2::guides(fill = ggplot2::guide_legend(nrow = if (length(methods) > 3L) 2 else 1,
                                                  byrow = TRUE))
  }

  slot <- cowplot::plot_grid
  plots <- lapply(types, function(type) {
    p <- make_panel(type)
    ggplot2::ggsave(panels[[type]], p, width = 18, height = 16, device = pdf_device, bg = "white")
    caption <- cowplot::ggdraw() +
      cowplot::draw_label(captions[[type]], size = 40, fontfamily = "serif")
    slot(p, caption, ncol = 1, rel_heights = c(16, .7))
  })
  n <- length(plots)
  figure <- plots[[1L]]
  if (n >= 2L) figure <- slot(figure, NULL, plots[[2L]], nrow = 1, rel_widths = c(.48, .04, .48))
  if (n == 3L) {
    bottom <- slot(NULL, plots[[3L]], NULL, nrow = 1, rel_widths = c(.26, .48, .26))
    figure <- slot(figure, NULL, bottom, ncol = 1, rel_heights = c(1, .02, 1))
  }
  width <- if (n == 1L) 18 else 37.5
  height <- if (n == 3L) 33.734 else 16.7
  ggplot2::ggsave(outputs[["pdf"]], figure, width = width, height = height,
                  device = pdf_device, bg = "white")
  ggplot2::ggsave(outputs[["png"]], figure, width = width, height = height, dpi = 100,
                  device = grDevices::png, bg = "white")
  invisible(outputs)
}
