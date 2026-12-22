write_ibd_figures <- function(X, layers, cluster, groups, out_dir) {
  samples <- split(seq_along(cluster), factor(cluster, levels = 1:3, labels = paste0("S", 1:3)))
  draw_ibd_summary_pdf(file.path(out_dir, "ibd_bicluster_mean_raw_and_recon.pdf"),
                       X, layers, samples, groups$full)
  draw_ibd_loading_curves_pdf(layers, file.path(out_dir, "ibd_feature_curve_details.pdf"))
  panels <- data.frame(sample = c(1, 3, 2, 3, 3), feature = c(1, 1, 2, 2, 3),
                       color = c("firebrick", "darkgreen", "steelblue", "darkorange2", "purple4"))
  for (i in seq_len(nrow(panels))) {
    s <- panels$sample[i]
    f <- panels$feature[i]
    name <- sprintf("ibd_raw_and_recon_all_features_S%d-F%d.pdf", s, f)
    draw_ibd_all_features_pdf(file.path(out_dir, name), X, layers, samples[[s]],
                              groups$display[[f]], ranks = 1:3, col_use = panels$color[i])
  }
  draw_pathway_example(file.path(out_dir, "ibd_pathway.pdf"), X, n = 10, p = 100, seed = 5)
  invisible(NULL)
}

reconstruct_rankK_var <- function(results_list, j, ranks, use_s = TRUE) {
  ranks <- ranks[ranks <= length(results_list)]
  xhat <- NULL
  for (h in ranks) {
    u_h <- as.numeric(results_list[[h]]$u)
    phi_h <- as.numeric(results_list[[h]]$varphi_list[[j]])
    s_h <- if (use_s) as.numeric(results_list[[h]]$s)[1] else 1
    part <- s_h * outer(u_h, phi_h)
    if (is.null(xhat)) {
      xhat <- part
    } else {
      xhat <- xhat + part
    }
  }
  xhat
}

raw_feature_matrix <- function(raw_list, j) {
  do.call(rbind, lapply(raw_list, function(one_sample) as.numeric(one_sample[[j]])))
}

mean_raw_recon <- function(raw_list, results_list, sample_index, j, ranks, recon_scale = 1) {
  raw_mat <- raw_feature_matrix(raw_list, j)
  recon_mat <- reconstruct_rankK_var(results_list, j, ranks = ranks)
  list(
    raw = colMeans(raw_mat[sample_index, , drop = FALSE], na.rm = TRUE),
    recon = recon_scale * colMeans(recon_mat[sample_index, , drop = FALSE], na.rm = TRUE)
  )
}

plot_raw_recon_panel <- function(raw_list, results_list, sample_index, j, ranks,
                                 col_use, title_prefix = "Feature", main_cex = 0.8,
                                 recon_scale = 1, raw_col = NULL, raw_cex = 1.1,
                                 curve_lwd = 3, axis_cex = 0.75,
                                 raw_alpha = 0.55, blank_first = TRUE) {
  mm <- mean_raw_recon(raw_list, results_list, sample_index, j, ranks,
                       recon_scale = recon_scale)
  L <- max(length(mm$raw), length(mm$recon))
  y <- c(mm$raw, mm$recon)
  ylim <- range(y, na.rm = TRUE)
  if (!all(is.finite(ylim)) || diff(ylim) == 0) ylim <- c(-1, 1)
  pad <- 0.12 * diff(ylim)
  raw_col <- if (is.null(raw_col)) adjustcolor(col_use, alpha.f = raw_alpha) else raw_col
  plot(
    seq_len(L), if (blank_first) rep(NA_real_, L) else mm$raw, pch = 16, cex = raw_cex,
    col = raw_col,
    ylim = ylim + c(-pad, pad),
    xlim = c(1, L),
    xlab = "", ylab = "", main = paste(title_prefix, j),
    cex.main = main_cex, cex.axis = axis_cex
  )
  if (blank_first) {
    points(seq_along(mm$raw), mm$raw, pch = 16, cex = raw_cex, col = raw_col)
  }
  lines(seq_along(mm$recon), mm$recon, col = col_use, lwd = curve_lwd, lty = 1)
  box()
}

plot_ibd_raw_recon_panel <- function(raw_list, results_list, sample_index, j, ranks,
                                     col_use, recon_scale = 1) {
  plot_raw_recon_panel(raw_list, results_list, sample_index, j, ranks,
                       col_use = col_use, title_prefix = "Pathway",
                       main_cex = 2, axis_cex = 1, raw_cex = 1.1,
                       raw_alpha = 0.55, curve_lwd = 3,
                       recon_scale = recon_scale, blank_first = TRUE)
}

yrange_include_zero <- function(curves, pad_frac = 0.02, pad_min = 0.0067) {
  yall <- unlist(curves)
  yall <- yall[is.finite(yall)]
  if (length(yall) == 0L) return(c(-0.0667, 0.0667))
  ymin <- min(min(yall), 0)
  ymax <- max(max(yall), 0)
  span <- ymax - ymin
  if (span <= 0) span <- max(1e-6, abs(ymax) + 1e-3)
  pad <- max(pad_frac * span, pad_min)
  lims <- c(ymin - pad, ymax + pad)
  if (abs(lims[1]) < pad_min) lims[1] <- -pad_min
  if (abs(lims[2]) < pad_min) lims[2] <- pad_min
  lims
}

draw_ibd_loading_curves_pdf <- function(results_list, file, n_var = 200) {
  k_use <- 1:3
  col_map <- c("red", "green", "blue")
  T_default <- 50
  get_curve <- function(j, k) {
    pl <- results_list[[k]]$varphi_list
    y <- if (j <= length(pl)) pl[[j]] else NULL
    if (is.null(y)) rep(0, T_default) else as.numeric(y)
  }
  y_pool <- c()
  for (j in seq_len(n_var)) {
    for (k in k_use) y_pool <- c(y_pool, get_curve(j, k))
  }
  ylim_global <- yrange_include_zero(list(y_pool))
  draw_page <- function(var_idx, add_legend = FALSE, page_title = NULL,
                        legend_cex = 1.6, legend_lwd = 8, legend_xy = c(0.5, 0.32)) {
    nr <- 10
    nc <- 8
    n_panel <- nr * nc
    par(mfrow = c(nr, nc), oma = c(2, 1, 3, 1))
    for (ii in seq_len(n_panel)) {
      if (ii <= length(var_idx)) {
        j <- var_idx[ii]
        curves_all <- lapply(k_use, function(k) get_curve(j, k))
        Tj <- max(vapply(curves_all, length, integer(1)))
        if (!is.finite(Tj) || Tj <= 0) Tj <- T_default
        curves_all <- lapply(curves_all, function(y) {
          if (length(y) < Tj) c(y, rep(0, Tj - length(y))) else y[seq_len(Tj)]
        })
        par(mar = c(2.4, 4.2, 3.0, 0.8))
        plot(NA, xlim = c(1, Tj), ylim = ylim_global, type = "n",
             xlab = "", ylab = "", main = paste0("Pathway ", j),
             xaxt = "s", yaxt = "s", cex.main = 4, cex.axis = 1.5)
        box()
        abline(h = 0, lty = 2, col = "gray70")
        for (idx in seq_along(k_use)) {
          y <- curves_all[[idx]]
          good <- which(is.finite(y))
          if (length(good)) lines(good, y[good], col = col_map[idx], lwd = 5)
        }
      } else {
        par(mar = c(0, 0, 0, 0))
        plot.new()
      }
    }
    if (!is.null(page_title)) {
      mtext(page_title, outer = TRUE, side = 3, line = 1, cex = 1.5, font = 2)
    }
    if (add_legend) {
      par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0), xpd = NA)
      plot.new()
      legend(x = legend_xy[1], y = legend_xy[2],
             legend = c("Sparse layer 1", "Sparse layer 2", "Sparse layer 3"),
             col = col_map, lty = 1, lwd = legend_lwd, horiz = TRUE,
             bty = "n", cex = legend_cex, xjust = 0.5, yjust = 0.5)
    }
  }
  pdf(file, width = 28, height = 32, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  draw_page(1:80, page_title = "IBD Pathway Curves: 1-80")
  draw_page(81:160, page_title = "IBD Pathway Curves: 81-160")
  draw_page(161:200, add_legend = TRUE, page_title = "IBD Pathway Curves: 161-200",
            legend_cex = 8, legend_lwd = 20, legend_xy = c(0.5, 0.33))
}

draw_ibd_all_features_pdf <- function(file, raw_list, results_list, sample_index, feature_ids,
                                      ranks, col_use, recon_scale = 1) {
  feature_ids <- sort(unique(as.integer(feature_ids)))
  nrow_page <- 7
  ncol_page <- 5
  per_page <- nrow_page * ncol_page
  pages <- split(feature_ids, ceiling(seq_along(feature_ids) / per_page))
  pdf(file, width = 12, height = 12, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  for (pp in seq_along(pages)) {
    ids <- pages[[pp]]
    panel_mat <- matrix(seq_len(per_page), nrow = nrow_page, ncol = ncol_page, byrow = TRUE)
    legend_id <- per_page + 1
    layout(rbind(panel_mat, rep(legend_id, ncol_page)),
           heights = c(rep(1, nrow_page), 0.22))
    par(oma = c(1.2, 2.5, 4.5, 1.0))
    for (slot in seq_len(per_page)) {
      par(mar = c(3.0, 3.0, 3.0, 1.2), mgp = c(1.8, 0.6, 0), tcl = -0.25)
      if (slot <= length(ids)) {
        plot_ibd_raw_recon_panel(raw_list, results_list, sample_index, ids[slot],
                                 ranks = ranks, col_use = col_use,
                                 recon_scale = recon_scale)
      } else {
        plot.new()
      }
    }
  }
}

get_inner_ticks <- function(ylim_row, n = 5, trim_frac = 0.08, digits = 1) {
  span <- diff(ylim_row)
  if (!is.finite(span) || span <= 0) {
    at_vals <- seq(ylim_row[1], ylim_row[2], length.out = n)
    lab_vals <- round(at_vals, digits)
    if (length(unique(lab_vals)) < n) lab_vals <- round(at_vals, digits + 1)
    return(list(at = at_vals, labels = lab_vals))
  }
  lower <- ylim_row[1] + trim_frac * span
  upper <- ylim_row[2] - trim_frac * span
  at_vals <- seq(lower, upper, length.out = n)
  lab_vals <- round(at_vals, digits)
  if (length(unique(lab_vals)) < n) lab_vals <- round(at_vals, digits + 1)
  list(at = at_vals, labels = lab_vals)
}

reorder_legend_rowwise <- function(labels, cols, ncol) {
  n <- length(labels)
  nrow_leg <- ceiling(n / ncol)
  out_labels <- rep(NA_character_, nrow_leg * ncol)
  out_cols <- rep(NA_character_, nrow_leg * ncol)
  for (r in seq_len(nrow_leg)) {
    for (c in seq_len(ncol)) {
      k <- (r - 1) * ncol + c
      if (k <= n) {
        pos <- (c - 1) * nrow_leg + r
        out_labels[pos] <- labels[k]
        out_cols[pos] <- cols[k]
      }
    }
  }
  keep <- !is.na(out_labels)
  list(labels = out_labels[keep], cols = out_cols[keep])
}

draw_ibd_summary_pdf <- function(file, raw_list, results_list, sample_groups, feature_groups) {
  set.seed(4)
  n_pick <- 3
  picked <- lapply(feature_groups, function(v) sort(sample(unique(as.integer(v)), n_pick, replace = FALSE)))
  vars_plot <- unlist(picked, use.names = FALSE)
  k_of_col <- rep(seq_along(picked), each = n_pick)
  rows <- seq_len(3)
  row_to_k <- c(1, 2, 1)
  row3_all <- TRUE
  cols <- c("S1-F1" = "firebrick", "S2-F2" = "steelblue", "S3-F1" = "darkgreen",
            "S3-F2" = "darkorange2", "S3-F3" = "purple4")
  legend_labs <- c("Bicluster 1 (S1-F1)", "Bicluster 2 (S2-F2)",
                   "Bicluster 3 (S3-F1)", "Bicluster 4 (S3-F2)",
                   "Bicluster 5 (S3-F3)")
  names(legend_labs) <- names(cols)

  row_ylim <- lapply(rows, function(r) {
    active_cols <- if (row3_all && r == 3) seq_along(vars_plot) else which(k_of_col == row_to_k[r])
    yy <- unlist(lapply(active_cols, function(pos) {
      sample_name <- paste0("S", r)
      mm <- mean_raw_recon(raw_list, results_list, sample_groups[[sample_name]],
                           vars_plot[pos], ranks = 1:3)
      c(mm$raw, mm$recon)
    }), use.names = FALSE)
    lim <- range(yy, na.rm = TRUE)
    if (!all(is.finite(lim)) || diff(lim) == 0) lim <- c(-1, 1)
    pad <- 0.18 * diff(lim)
    lim + c(-pad, pad)
  })

  n_spacer <- length(picked) - 1L
  total_plot_cols <- length(vars_plot) + n_spacer
  total_cols <- 1L + total_plot_cols
  plot_col_positions <- integer(length(vars_plot))
  current_col <- 2L
  for (g in seq_along(picked)) {
    idx <- ((g - 1L) * n_pick + 1L):(g * n_pick)
    plot_col_positions[idx] <- current_col:(current_col + n_pick - 1L)
    current_col <- current_col + n_pick
    if (g < length(picked)) current_col <- current_col + 1L
  }
  spacer_positions <- setdiff(seq_len(total_cols), c(1L, plot_col_positions))

  mat <- matrix(0L, nrow = 5L, ncol = total_cols)
  counter <- 0L
  mat[1, 1] <- counter <- counter + 1L
  header_ids <- counter + seq_along(picked)
  counter <- max(header_ids)
  row_ids <- counter + rows
  counter <- max(row_ids)
  plot_ids <- matrix(counter + seq_len(length(rows) * length(vars_plot)),
                     nrow = length(rows), byrow = TRUE)
  counter <- max(plot_ids)
  mat[5, 1] <- counter <- counter + 1L
  mat[5, 2:total_cols] <- counter + 1L

  for (g in seq_along(picked)) {
    idx <- ((g - 1L) * n_pick + 1L):(g * n_pick)
    mat[1, plot_col_positions[idx]] <- header_ids[g]
  }
  for (r in rows) {
    mat[1 + r, 1] <- row_ids[r]
    mat[1 + r, plot_col_positions] <- plot_ids[r, ]
  }

  widths <- numeric(total_cols)
  widths[1] <- 0.70
  widths[plot_col_positions] <- 1
  widths[spacer_positions] <- 0.40

  pdf(file, width = 120, height = 110)
  old_par <- par(no.readonly = TRUE)
  on.exit({
    par(old_par)
    dev.off()
  }, add = TRUE)
  layout(mat, heights = c(0.70, 1, 1, 1, 1.80), widths = widths)
  par(oma = c(1.0, 1.3, 0.8, 1.5), xaxs = "i", yaxs = "i")

  par(mar = c(0, 0, 0, 0))
  plot.new()
  for (g in seq_along(picked)) {
    par(mar = c(0.2, 0.6, 0.2, 0.6), xpd = NA)
    plot.new()
    plot.window(xlim = c(0, n_pick), ylim = c(0, 1))
    rect(0.02, 0.55, n_pick - 0.02, 0.98, col = adjustcolor("grey85", alpha.f = 0.85),
         border = "grey30", lwd = 3)
    text(n_pick / 2, 0.77, labels = paste0("F", g), cex = 25, font = 2)
    for (within_block in seq_len(n_pick)) {
      x <- within_block - 0.5
      text(x, 0.39, "Pathway", cex = 20, font = 2)
      text(x, 0.11, picked[[g]][within_block], cex = 20, font = 2)
    }
  }

  for (r in rows) {
    par(mar = c(10, 0.1, 10, 0.1), xpd = NA)
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1))
    text(0.52, 0.5, paste0("S", r), cex = 25, font = 2)
  }

  for (r in rows) {
    sample_name <- paste0("S", r)
    y_ticks <- get_inner_ticks(row_ylim[[r]], n = 5, trim_frac = 0.08, digits = 1)
    for (pos in seq_along(vars_plot)) {
      j <- vars_plot[pos]
      k_col <- k_of_col[pos]
      should_draw <- if (row3_all && r == 3) TRUE else k_col == row_to_k[r]
      combo <- if (should_draw) {
        if (row3_all && r == 3) paste0("S3-F", k_col) else paste0("S", r, "-F", row_to_k[r])
      } else {
        NA_character_
      }
      par(mar = c(8, 6, 20, 3), mgp = c(2, 0.8, 0), tcl = -0.35, lwd = 5)
      lim <- row_ylim[[r]]
      L <- length(raw_list[[1]][[j]])
      plot(seq_len(L), rep(NA_real_, L), type = "n", ylim = lim, xlim = c(-0.8, L + 0.8),
           xaxt = "n", yaxt = "n", xlab = "", ylab = "", main = "")
      if (should_draw) {
        mm <- mean_raw_recon(raw_list, results_list, sample_groups[[sample_name]],
                             j, ranks = 1:3)
        points(seq_along(mm$raw), mm$raw, pch = 16, cex = 6,
               col = adjustcolor(cols[[combo]], alpha.f = 0.65))
        lines(seq_along(mm$recon), mm$recon, col = cols[[combo]], lwd = 40)
      }
      if (pos == 1L) axis(2, at = y_ticks$at, labels = y_ticks$labels,
                          las = 1, cex.axis = 13, lwd = 5, lwd.ticks = 5)
      if (r == max(rows)) axis(1, at = seq(0, L, by = 10), labels = seq(0, L, by = 10),
                              cex.axis = 13, lwd = 5, lwd.ticks = 5)
      box(lwd = 3)
    }
  }

  par(mar = c(0, 0, 0, 0))
  plot.new()
  plot.new()
  legend_reord <- reorder_legend_rowwise(
    labels = unname(legend_labs),
    cols = unname(cols[names(legend_labs)]),
    ncol = 3
  )
  legend("center", legend = legend_reord$labels, col = legend_reord$cols,
         lty = 1, lwd = 50, ncol = 3, bty = "n", cex = 26,
         x.intersp = 1.4, y.intersp = 1.4)
}

draw_pathway_example <- function(file, std_A, n = 10, p = 100, seed = 5) {
  set.seed(seed)
  ids <- sample(seq_along(std_A), n)
  plot_df <- do.call(rbind, lapply(ids, function(i) {
    v <- as.numeric(std_A[[i]][[p]])
    keep <- is.finite(v)
    data.frame(id = factor(i), time = which(keep), value = v[keep])
  }))
  p_plt <- ggplot2::ggplot(plot_df, ggplot2::aes(time, value, group = id, color = id)) +
    ggplot2::geom_line(alpha = 0.8, linewidth = 0.9) +
    ggplot2::geom_point(alpha = 0.8, size = 1.8) +
    ggplot2::labs(x = "Time", y = paste0("Pathway ", p)) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.major = ggplot2::element_line(linewidth = 0.3),
          panel.grid.minor = ggplot2::element_line(linewidth = 0.2),
          legend.position = "none",
          axis.title.x = ggplot2::element_text(size = 20),
          axis.title.y = ggplot2::element_text(size = 20),
          axis.text.x = ggplot2::element_text(size = 15),
          axis.text.y = ggplot2::element_text(size = 15))
  ggplot2::ggsave(file, p_plt, width = 8, height = 5, units = "in")
}
