write_eeg_figures <- function(X, layers, cluster, groups, data_dir, out_dir) {
  channels <- read.csv(file.path(data_dir, "eeg_channel_names.csv"),
                       stringsAsFactors = FALSE)$channel
  stopifnot(length(channels) == 64L, !anyNA(channels))
  eeg_cluster_maps(channels, groups, out_dir)
  display <- eeg_orient_for_display(layers, groups)
  eeg_plot_loadings(display, groups, file.path(out_dir, "eeg_feature_curve.pdf"))

  panels <- data.frame(sample = 1:3, feature = c(3, 1, 2),
                       color = c("firebrick", "steelblue", "darkgreen"))
  for (i in 1:3) {
    s <- panels$sample[i]
    f <- panels$feature[i]
    filename <- sprintf("eeg_raw_and_recon_all_features_S%d-F%d.pdf", s, f)
    eeg_plot_reconstruction(X, layers, which(cluster == s), groups[[f]],
                            panels$color[i], file.path(out_dir, filename))
  }
  invisible(NULL)
}

eeg_retained_channels <- function(layer) {
  norms <- vapply(layer$varphi_list, function(v) sqrt(sum(v^2)), numeric(1))
  active <- which(norms > 0)
  if (!length(active)) stop("No electrodes with nonzero loadings in this layer.")
  active[norms[active] >= 0.05 * median(norms[active])]
}

eeg_write_tables <- function(cluster, association, out_dir) {
  alcoholic <- seq_along(cluster) <= 77L
  counts <- t(vapply(1:3, function(s) {
    ids <- which(cluster == s)
    c(Alcoholic = sum(alcoholic[ids]), Control = sum(!alcoholic[ids]))
  }, numeric(2)))
  rownames(counts) <- paste0("S", 1:3)
  p_value <- fisher.test(counts)$p.value
  save_table_pdf(eeg_fmt_phenotype(counts, p_value), file.path(out_dir, "eeg_phenotype.pdf"), number = 3)
  save_table_pdf(eeg_fmt_assoc(association$mean, association$sd),
                 file.path(out_dir, "eeg_association.pdf"), number = 2)
}

eeg_orient_for_display <- function(layers, groups) {
  for (k in 2:3) {
    values <- unlist(layers[[k]]$varphi_list[groups[[k]]], use.names = FALSE)
    direction <- sum(values)
    if (direction == 0) direction <- values[which.max(abs(values))]
    if (direction < 0) {
      layers[[k]]$u <- -layers[[k]]$u
      layers[[k]]$varphi_list <- lapply(layers[[k]]$varphi_list, function(v) -v)
    }
  }
  layers
}

eeg_plot_loadings <- function(layers, groups, file) {
  colors <- c("red", "green", "blue")
  pdf(file, width = 40, height = 40)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(8, 8), cex.axis = 4, cex.main = 5)
  for (j in 1:64) {
    title <- sprintf("Electrode %d", j)
    active <- which(vapply(groups, function(ids) j %in% ids, logical(1)))
    if (!length(active)) {
      plot(NA, xlim = c(1, 50), ylim = c(-0.0667, 0.0667), type = "n",
           xlab = "", ylab = "", main = title)
      abline(h = 0, col = "black", lwd = 1)
      box()
      next
    }
    curves <- lapply(active, function(k) as.numeric(layers[[k]]$varphi_list[[j]]))
    limits <- range(0, unlist(curves))
    pad <- max(0.02 * diff(limits), 0.0067)
    plot(seq_along(curves[[1]]), curves[[1]], type = "l", col = colors[active[1]],
         xlab = "", ylab = "", main = title, xlim = c(1, length(curves[[1]])),
         ylim = limits + c(-pad, pad))
    box()
    for (i in seq_along(active)[-1]) {
      lines(seq_along(curves[[i]]), curves[[i]], col = colors[active[i]])
    }
  }
}

eeg_plot_reconstruction <- function(X, layers, subjects, electrodes, color, file) {
  pages <- split(electrodes, ceiling(seq_along(electrodes) / 30))
  pdf(file, width = 12, height = 12, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  for (page in pages) {
    par(mfrow = c(6, 5), mar = c(3, 3, 3, 1.2), oma = c(0, 0, 0, 0))
    for (j in page) {
      observed <- do.call(rbind, lapply(X[subjects], function(x) as.numeric(x[[j]])))
      fitted <- Reduce("+", lapply(layers, function(layer) {
        layer$s * outer(as.numeric(layer$u)[subjects], as.numeric(layer$varphi_list[[j]]))
      }))
      raw <- colMeans(observed, na.rm = TRUE)
      recon <- colMeans(fitted, na.rm = TRUE)
      times <- seq_along(raw)
      limits <- range(raw, recon, na.rm = TRUE)
      if (diff(limits) == 0) limits <- c(-1, 1)
      pad <- 0.12 * diff(limits)
      plot(times, rep(NA_real_, length(times)), pch = 16, cex = 1, col = "black",
           ylim = limits + c(-pad, pad), xlim = range(times), xlab = "", ylab = "",
           main = paste("Electrode", j), cex.main = 0.9, cex.axis = 0.75)
      points(times, raw, pch = 16, cex = 1, col = "black")
      lines(times, recon, col = color, lwd = 3, lty = 1)
      box()
    }
    for (blank in seq_len(30 - length(page))) plot.new()
  }
}

eeg_name_to_xy <- function(nm) {
  u <- toupper(nm)
  if (u == "ND") return(c(0, 1.10))
  if (u == "X") return(c(-1.08, 0.88))
  if (u == "Y") return(c(1.08, 0.88))
  y_map <- c(FP = 0.95, AF = 0.85, F = 0.73, FT = 0.63, FC = 0.53,
             C = 0.38, TP = 0.24, CP = 0.26, P = 0.12, PO = 0.00,
             O = -0.12, T = 0.42)
  if (u %in% c("FZ", "FPZ", "AFZ", "FCZ", "CZ", "CPZ", "PZ", "POZ", "OZ")) {
    base2 <- sub("Z$", "", u)
    base2 <- if (base2 %in% names(y_map)) base2 else substr(base2, 1, 1)
    return(c(0, as.numeric(y_map[base2])))
  }
  prefix <- if (substr(u, 1, 2) %in% c("FP", "AF", "FT", "FC", "TP", "CP", "PO")) substr(u, 1, 2) else substr(u, 1, 1)
  if (!prefix %in% names(y_map)) return(c(NA_real_, NA_real_))
  m <- regexpr("[0-9]+$", u)
  if (m == -1) return(c(NA_real_, NA_real_))
  num <- as.integer(regmatches(u, m))
  dist <- c("1" = 0.16, "2" = 0.16, "3" = 0.33, "4" = 0.33,
            "5" = 0.55, "6" = 0.55, "7" = 0.78, "8" = 0.78)
  x <- unname(as.numeric(dist[as.character(num)]))
  x <- ifelse(num %% 2 == 1, -x, x)
  c(as.numeric(x), as.numeric(y_map[prefix]))
}

eeg_cluster_maps <- function(ch_names, feature_groups, out_dir) {
  image <- tempfile(fileext = ".png")
  on.exit(unlink(image))
  coords <- as.data.frame(t(sapply(ch_names, eeg_name_to_xy)))
  colnames(coords) <- c("x", "y")
  coords$name <- ch_names
  is_aux <- toupper(coords$name) %in% c("X", "Y", "ND")
  y_eeg <- coords$y[!is_aux]
  y_mid <- (max(y_eeg, na.rm = TRUE) + min(y_eeg, na.rm = TRUE)) / 2
  y_half <- (max(y_eeg, na.rm = TRUE) - min(y_eeg, na.rm = TRUE)) / 2
  target_half <- (1 - 0.08) * 0.92
  sy <- if (y_half > 0) target_half / y_half else 1
  coords$y[!is_aux] <- (coords$y[!is_aux] - y_mid) * sy
  r <- sqrt(coords$x^2 + coords$y^2)
  s <- min(1, (1 - 0.08) / max(r[!is_aux], na.rm = TRUE))
  coords$x[!is_aux] <- coords$x[!is_aux] * s
  coords$y[!is_aux] <- coords$y[!is_aux] * s
  coords$x[is_aux] <- coords$x[is_aux] * 1.10
  coords$y[is_aux] <- coords$y[is_aux] * 1.10
  for (k in 1:3) {
    d <- coords
    d$selected <- FALSE
    d$selected[feature_groups[[k]]] <- TRUE
    head_circle <- data.frame(ang = seq(0, 2 * pi, length.out = 400))
    head_circle$x <- cos(head_circle$ang)
    head_circle$y <- sin(head_circle$ang)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = x, y = y)) +
      ggplot2::geom_path(data = head_circle, ggplot2::aes(x = x, y = y), linewidth = 1, inherit.aes = FALSE) +
      ggplot2::annotate("text", x = 0, y = 1.12, label = "Front", size = 8) +
      ggplot2::annotate("text", x = 0, y = -1.12, label = "Back", size = 8) +
      ggplot2::geom_point(ggplot2::aes(fill = selected), shape = 21, size = 7, color = "black", na.rm = TRUE) +
      ggplot2::geom_text(ggplot2::aes(label = name), vjust = -1.2, size = 4.5, check_overlap = TRUE) +
      ggplot2::scale_fill_manual(values = c(`FALSE` = "#D0D0D0", `TRUE` = "#2C7FB8")) +
      ggplot2::coord_fixed(xlim = c(-1.35, 1.35), ylim = c(-1.40, 1.40)) +
      ggplot2::theme_void() +
      ggplot2::theme(legend.position = "none", plot.title = ggplot2::element_text(hjust = 0.5, size = 30)) +
      ggplot2::ggtitle(paste("Feature Group", k))
    ggplot2::ggsave(image, p, width = 8, height = 8, dpi = 300, bg = "white")
    save_eeg_image(image, file.path(out_dir, paste0("eeg_cluster_", k, ".pdf")))
  }
}

eeg_fmt_assoc <- function(mean_mat, sd_mat) {
  mean_t <- t(mean_mat)
  sd_t <- t(sd_mat)
  c(
    "\\small",
    "\\setlength{\\tabcolsep}{3pt}",
    "\\begin{tabular}{l *{3}{>{\\raggedleft\\arraybackslash}p{1.9cm}}}",
    "\\hline",
    " & $\\pmb{F}_1$ & $\\pmb{F}_2$ & $\\pmb{F}_3$ \\\\",
    "\\hline",
    sprintf("$\\pmb{S}_1$ & %.2f (%.2f) & %.2f (%.2f) & \\pmb{%.2f (%.2f)} \\\\",
            mean_t[1, 1], sd_t[1, 1], mean_t[1, 2], sd_t[1, 2], mean_t[1, 3], sd_t[1, 3]),
    sprintf("$\\pmb{S}_2$ & \\pmb{%.2f (%.2f)} & %.2f (%.2f) & %.2f (%.2f) \\\\",
            mean_t[2, 1], sd_t[2, 1], mean_t[2, 2], sd_t[2, 2], mean_t[2, 3], sd_t[2, 3]),
    sprintf("$\\pmb{S}_3$ & %.2f (%.2f) & \\pmb{%.2f (%.2f)} & %.2f (%.2f) \\\\",
            mean_t[3, 1], sd_t[3, 1], mean_t[3, 2], sd_t[3, 2], mean_t[3, 3], sd_t[3, 3]),
    "\\hline",
    "\\end{tabular}",
    r"---(\caption{Bootstrap mean (SD) of association scores \(r_{jk}\) between sample clusters \(\{\pmb{S}_j\}_{j=1}^{3}\) and feature clusters \(\{\pmb{F}_k\}_{k=1}^{3}\) in the EEG dataset. Bootstrap replicates were obtained by resampling subjects with replacement and recomputing \(r_{jk}\) in each replicate.})---"
  )
}

eeg_fmt_pct0 <- function(count, total) sprintf("%d (%.0f\\%%)", count, 100 * count / total)
eeg_fmt_p <- function(p) ifelse(p < 0.001, "$<0.001$", sprintf("%.4f", p))

eeg_fmt_phenotype <- function(tab, p_value) {
  sizes <- rowSums(tab)
  c(
    "\\small",
    "\\setlength{\\tabcolsep}{6pt}",
    "\\begin{tabular}{l l",
    "                >{\\centering\\arraybackslash}p{1.6cm}",
    "                >{\\centering\\arraybackslash}p{1.6cm}",
    "                >{\\centering\\arraybackslash}p{1.6cm}",
    "                >{\\centering\\arraybackslash}p{2.2cm}}",
    "\\hline",
    " &  & \\multicolumn{3}{c}{Sample clusters (N)} & \\multirow{2}{*}{P-value} \\\\",
    "\\cline{3-5}",
    sprintf(" &  & 1 (%d) & 2 (%d) & 3 (%d) & \\\\", sizes[1], sizes[2], sizes[3]),
    "\\hline",
    "\\multirow{2}{*}{Type}",
    sprintf("  & Alcoholic  & %s & %s & %s  & \\multirow{2}{*}{%s} \\\\",
            eeg_fmt_pct0(tab[1, "Alcoholic"], sizes[1]), eeg_fmt_pct0(tab[2, "Alcoholic"], sizes[2]),
            eeg_fmt_pct0(tab[3, "Alcoholic"], sizes[3]), eeg_fmt_p(p_value)),
    sprintf("  & Control    & %s  & %s & %s  & \\\\",
            eeg_fmt_pct0(tab[1, "Control"], sizes[1]), eeg_fmt_pct0(tab[2, "Control"], sizes[2]),
            eeg_fmt_pct0(tab[3, "Control"], sizes[3])),
    "\\hline",
    "\\end{tabular}",
    r"---(\caption{Association between sample clusters and participant type (Alcoholic vs.\ Control) in the EEG dataset. Entries are counts (percentages) within each sample cluster; the \(P\)-value is from Fisher's exact test.})---"
  )
}

save_eeg_image <- function(image, file) {
  document <- c(
    "\\documentclass{article}\\usepackage{graphicx}",
    "\\usepackage[active,tightpage]{preview}\\setlength{\\PreviewBorder}{0pt}",
    "\\begin{document}\\begin{preview}",
    "\\includegraphics[width=8in]{figure.png}",
    "\\end{preview}\\end{document}"
  )
  compile_pdf(document, file, image = image)
}

write_eeg_examples <- function(X, data_dir, out_dir) {
  for (id in c(22, 113)) {
    image <- file.path(data_dir, "original_sample_figures", sprintf("eeg_sample_%d.png", id))
    save_eeg_image(image, file.path(out_dir, sprintf("eeg_sample_%d.pdf", id)))
  }

  channels <- read.csv(file.path(data_dir, "eeg_channel_names.csv"))$channel
  fp1 <- match("FP1", channels)
  stopifnot(!is.na(fp1))
  set.seed(5L)
  ids <- sample(seq_along(X), 10L)
  points <- do.call(rbind, lapply(ids, function(i) {
    signal <- as.numeric(X[[i]][[fp1]])
    t <- which(is.finite(signal))
    data.frame(subject = i, time = t, value = signal[t])
  }))
  points$subject <- factor(points$subject, levels = ids)
  p <- ggplot2::ggplot(points, ggplot2::aes(time, value, group = subject, colour = subject)) +
    ggplot2::geom_line(alpha = 0.8, linewidth = 0.9) +
    ggplot2::geom_point(alpha = 0.8, size = 1.8) +
    ggplot2::labs(x = "Time index (256 Hz)", y = "EEG amplitude") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.major = ggplot2::element_line(linewidth = 0.3),
                   panel.grid.minor = ggplot2::element_line(linewidth = 0.2),
                   legend.position = "none",
                   axis.title.x = ggplot2::element_text(size = 20),
                   axis.title.y = ggplot2::element_text(size = 17.5),
                   axis.text.x = ggplot2::element_text(size = 15),
                   axis.text.y = ggplot2::element_text(size = 15))
  ggplot2::ggsave(file.path(out_dir, "eeg_single_electrode_subject_trajectories.pdf"),
                  plot = p, device = grDevices::pdf, width = 8, height = 5,
                  units = "in", family = "Helvetica")
  invisible(NULL)
}
