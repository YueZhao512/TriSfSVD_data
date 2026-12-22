write_ibd_tables <- function(phenotype, association, out_dir) {
  save_table_pdf(ibd_phenotype_tex(phenotype), file.path(out_dir, "ibd_phenotype.pdf"),
                 number = 1, manuscript = TRUE)
  save_table_pdf(ibd_association_tex(association$mean, association$sd),
                 file.path(out_dir, "ibd_association.pdf"), number = 2, manuscript = TRUE)
  invisible(list(phenotype = phenotype, association = association))
}

ibd_phenotype <- function(clinical, cluster) {
  group <- factor(cluster, levels = 1:3, labels = paste0("S", 1:3))
  clinical$ESR[clinical$ESR >= 999] <- NA_real_
  diagnosis <- table(group, factor(clinical$diagnosis, levels = c("Non-IBD", "CD", "UC")))
  sex <- table(group, factor(clinical$sex, levels = c("Female", "Male")))
  race <- table(clinical$race, group)
  list(
    sizes = lengths(split(cluster, group)),
    ibd_counts = diagnosis, p_ibd = fisher.test(diagnosis)$p.value,
    sex_counts = sex, p_sex = fisher.test(sex)$p.value,
    tab_race = race, p_race = fisher.test(race)$p.value,
    age_vals = split(clinical$age_at_diagnosis, group),
    p_age = kruskal.test(clinical$age_at_diagnosis, group)$p.value,
    crp_vals = split(clinical$CRP, group),
    p_crp = kruskal.test(clinical$CRP, group)$p.value,
    esr_vals = split(clinical$ESR, group),
    p_esr = kruskal.test(clinical$ESR, group)$p.value
  )
}

ibd_fmt_count_pct <- function(count, total) sprintf("%d (%.1f\\%%)", count, 100 * count / total)
ibd_fmt_mean_sd <- function(x, digits = 2) sprintf(paste0("%.", digits, "f (%.", digits, "f)"),
                                               mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
ibd_fmt_p <- function(p) ifelse(p < 0.0001, "<0.0001", sprintf("%.4f", p))

ibd_phenotype_tex <- function(x) {
  sizes <- x$sizes
  ibd <- x$ibd_counts
  sex <- x$sex_counts
  race <- x$tab_race
  race_levels <- rownames(race)
  race_line <- function(label, p_value = "") {
    vals <- as.integer(race[label, paste0("S", 1:3)])
    sprintf("  & \\parbox[t]{3.6cm}{\\scriptsize %s} & %d & %d & %d & %s \\\\",
            label, vals[1], vals[2], vals[3], p_value)
  }
  c(
    "\\small",
    "\\setlength{\\tabcolsep}{6pt}",
    "\\begin{tabular}{",
    "  >{\\raggedright\\arraybackslash}p{2.2cm}",
    "  >{\\raggedright\\arraybackslash}p{3.6cm}",
    "  >{\\centering\\arraybackslash}p{1.6cm}",
    "  >{\\centering\\arraybackslash}p{1.6cm}",
    "  >{\\centering\\arraybackslash}p{1.6cm}",
    "  >{\\centering\\arraybackslash}p{2.2cm}}",
    "\\hline",
    " &  & \\multicolumn{3}{c}{Sample clusters (N)} & \\multirow{2}{*}{P-value} \\\\",
    "\\cline{3-5}",
    sprintf(" &  & $\\pmb{S}_1$ (%d) & $\\pmb{S}_2$ (%d) & $\\pmb{S}_3$ (%d) & \\\\", sizes[1], sizes[2], sizes[3]),
    "\\hline",
    sprintf("\\multirow{3}{*}{IBD type}\n  & Non-IBD & %s & %s & %s & \\multirow{3}{*}{%s} \\\\",
            ibd_fmt_count_pct(ibd[1, "Non-IBD"], sizes[1]), ibd_fmt_count_pct(ibd[2, "Non-IBD"], sizes[2]),
            ibd_fmt_count_pct(ibd[3, "Non-IBD"], sizes[3]), ibd_fmt_p(x$p_ibd)),
    sprintf("  & CD      & %s & %s & %s & \\\\",
            ibd_fmt_count_pct(ibd[1, "CD"], sizes[1]), ibd_fmt_count_pct(ibd[2, "CD"], sizes[2]),
            ibd_fmt_count_pct(ibd[3, "CD"], sizes[3])),
    sprintf("  & UC      & %s & %s & %s & \\\\",
            ibd_fmt_count_pct(ibd[1, "UC"], sizes[1]), ibd_fmt_count_pct(ibd[2, "UC"], sizes[2]),
            ibd_fmt_count_pct(ibd[3, "UC"], sizes[3])),
    "\\hline",
    sprintf("\\multirow{2}{*}{Sex}\n  & Female  & %s & %s & %s & \\multirow{2}{*}{%s} \\\\",
            ibd_fmt_count_pct(sex[1, "Female"], sizes[1]), ibd_fmt_count_pct(sex[2, "Female"], sizes[2]),
            ibd_fmt_count_pct(sex[3, "Female"], sizes[3]), ibd_fmt_p(x$p_sex)),
    sprintf("  & Male    & %s & %s & %s & \\\\",
            ibd_fmt_count_pct(sex[1, "Male"], sizes[1]), ibd_fmt_count_pct(sex[2, "Male"], sizes[2]),
            ibd_fmt_count_pct(sex[3, "Male"], sizes[3])),
    "\\hline",
    sprintf("\\multicolumn{2}{>{\\raggedright\\arraybackslash}p{5.8cm}}{\\small Age at diagnosis, mean (SD)}\n  & %s & %s & %s & %s \\\\",
            ibd_fmt_mean_sd(x$age_vals[[1]]), ibd_fmt_mean_sd(x$age_vals[[2]]), ibd_fmt_mean_sd(x$age_vals[[3]]), ibd_fmt_p(x$p_age)),
    sprintf("\\multicolumn{2}{>{\\raggedright\\arraybackslash}p{5.8cm}}{\\small CRP (C-Reactive Protein), mean (SD)}\n  & %s & %s & %s & %s \\\\",
            ibd_fmt_mean_sd(x$crp_vals[[1]]), ibd_fmt_mean_sd(x$crp_vals[[2]]), ibd_fmt_mean_sd(x$crp_vals[[3]]), ibd_fmt_p(x$p_crp)),
    sprintf("\\multicolumn{2}{>{\\raggedright\\arraybackslash}p{5.8cm}}{\\small ESR (Erythrocyte Sedimentation Rate), mean (SD)}\n  & %s & %s & %s & %s \\\\",
            ibd_fmt_mean_sd(x$esr_vals[[1]]), ibd_fmt_mean_sd(x$esr_vals[[2]]), ibd_fmt_mean_sd(x$esr_vals[[3]]), ibd_fmt_p(x$p_esr)),
    "\\hline",
    sprintf("\\multirow{%d}{*}{Race}", length(race_levels)),
    race_line(race_levels[1], sprintf("\\multirow{%d}{*}{%s}", length(race_levels), ibd_fmt_p(x$p_race))),
    vapply(race_levels[-1], race_line, character(1)),
    "\\hline",
    "\\end{tabular}",
    r"---(\caption{Associations between sample clusters and clinical phenotypes in the IBD dataset. Entries are counts (percentages) for categorical variables and mean (SD) for continuous variables. \(P\)-values are from Fisher's exact tests for categorical variables and Kruskal--Wallis tests for continuous variables. The table shows that the identified sample clusters differ significantly in IBD type and sex, whereas no significant differences are observed for age at diagnosis, CRP, ESR, or race.})---"
  )
}

ibd_association_tex <- function(mean_mat, sd_mat) {
  mean_t <- t(mean_mat)
  sd_t <- t(sd_mat)
  bold <- matrix(FALSE, nrow = 3, ncol = 3, dimnames = list(paste0("S", 1:3), paste0("F", 1:3)))
  bold[cbind(c("S1", "S2", "S3", "S3", "S3"), c("F1", "F2", "F1", "F2", "F3"))] <- TRUE
  fmt_cell <- function(i, j) {
    val <- sprintf("%.3f", mean_t[i, j])
    sd <- sprintf("%.3f", sd_t[i, j])
    if (bold[i, j]) val <- paste0("\\pmb{", val, "}")
    paste0(val, " (", sd, ")")
  }
  c(
    "\\begin{tabular}{cccc}",
    "\\hline",
    " & $\\pmb{F}_1$ & $\\pmb{F}_2$ & $\\pmb{F}_3$ \\\\",
    "\\hline",
    sprintf("$\\pmb{S}_1$ & %s & %s & %s \\\\", fmt_cell("S1", "F1"), fmt_cell("S1", "F2"), fmt_cell("S1", "F3")),
    sprintf("$\\pmb{S}_2$ & %s & %s & %s \\\\", fmt_cell("S2", "F1"), fmt_cell("S2", "F2"), fmt_cell("S2", "F3")),
    sprintf("$\\pmb{S}_3$ & %s & %s & %s \\\\", fmt_cell("S3", "F1"), fmt_cell("S3", "F2"), fmt_cell("S3", "F3")),
    "\\hline",
    "\\end{tabular}",
    r"---(\caption{Bootstrap mean (SD) of \(r_{jk}\) between sample clusters \(\{\pmb{S}_j\}_{j=1}^{3}\) and pathway groups \(\{\pmb{F}_k\}_{k=1}^{3}\). Bootstrap replicates were obtained by resampling subjects with replacement and recomputing \(r_{jk}\) in each replicate. Larger values indicate stronger dependence between a sample cluster and a pathway group, and therefore provide stronger evidence for interpreting that pair as a bicluster. The table indicates an overlapping association structure: \(\pmb{F}_1\) is strongly associated with both \(\pmb{S}_1\) and \(\pmb{S}_3\), \(\pmb{F}_2\) is most strongly associated with \(\pmb{S}_2\) but also shows a relatively strong association with \(\pmb{S}_3\), and \(\pmb{F}_3\) is most strongly associated with \(\pmb{S}_3\).})---"
  )
}

ibd_pathway_tables <- function(layers, data_dir, out_dir) {
  paths <- read.csv(file.path(data_dir, "pathway_names.csv"), stringsAsFactors = FALSE)
  stopifnot(identical(paths$index, seq_along(layers[[1]]$varphi_list)))
  l2 <- lapply(layers, function(z)
    vapply(z$varphi_list, function(v) sqrt(sum(as.numeric(v)^2)), numeric(1)))
  full <- lapply(l2, function(n) which(n > 0))
  display <- lapply(l2, function(n) which(n > 0 & n >= 0.05 * median(n[n > 0])))
  names(full) <- names(display) <- paste0("F", 1:3)
  species <- ifelse(grepl("s__", paths$name), sub(".*s__", "", paths$name),
                    ifelse(endsWith(paths$name, "unclassified"), "Unclassified",
                           "No explicit species label"))
  species <- sub("^Alistipes_putredinis_CAG_67$", "Alistipes_putredinis", species)
  species <- gsub("_", " ", species, fixed = TRUE)
  one <- names(which(table(species) == 1L))
  species[species %in% one] <- "Other single-occurrence species"
  order_in_paper <- c("Ruminococcus torques", "Unclassified", "Alistipes putredinis",
                      "Ruminococcus bicirculans", "No explicit species label",
                      "Alistipes finegoldii", "Bacteroides xylanisolvens",
                      "Other single-occurrence species")
  counts <- table(factor(species, levels = order_in_paper))
  stopifnot(sum(counts) == nrow(paths))
  distribution <- data.frame(species = c(order_in_paper, "Total"),
                             features = c(as.integer(counts), sum(counts)))
  distribution$percentage <- 100 * distribution$features / nrow(paths)
  species_labels <- distribution$species
  italic <- c(1, 3, 4, 6, 7)
  species_labels[italic] <- paste0("\\textit{", species_labels[italic], "}")
  rows <- sprintf("%s & %d & %.1f \\\\", species_labels, distribution$features,
                  distribution$percentage)
  species_table <- c(
    "\\small\\setlength{\\tabcolsep}{6pt}",
    "\\begin{tabular}{lcc}", "\\hline",
    "Species label in feature name & Number of features & Percentage (\\%) \\\\",
    "\\hline", head(rows, -1), "\\hline", tail(rows, 1), "\\hline", "\\end{tabular}",
    r"---(\caption{Distribution of bacterial species labels among the 200 retained species-stratified metagenomic pathways in the IBDMDB data. Species names are reported as they appear in the feature names. ``Unclassified'' denotes features ending with an unclassified label, and ``No explicit species label'' denotes features without a terminal species annotation. The category ``Other single-occurrence species'' includes \textit{Akkermansia muciniphila}, \textit{Roseburia hominis}, \textit{Roseburia inulinivorans}, \textit{Roseburia inulinivorans} CAG 15, \textit{Eubacterium eligens}, and \textit{Eubacterium rectale}.})---"
  )
  save_table_pdf(species_table, file.path(out_dir, "ibd_species_distribution.pdf"), number = 10)
  pathway_lists <- lapply(seq_along(display), function(k) {
    names_k <- paths$name[display[[k]]]
    label <- sprintf("Feature cluster $\\pmb{F}_%d$", k)
    c(
      if (k > 1) "\\clearpage",
      sprintf("\\noindent{\\Large\\textbf{Features included in feature cluster $\\pmb{F}_%d$ (%d features):}}",
              k, length(names_k)),
      "\\par\\vspace{3mm}\\footnotesize",
      "\\setlength{\\LTpre}{0pt}\\setlength{\\LTpost}{0pt}",
      "\\begin{longtable}{@{}>{\\RaggedRight\\arraybackslash}p{\\textwidth}@{}}",
      paste0("\\toprule\\textbf{", label, "} \\\\ \\midrule\\endfirsthead"),
      paste0("\\toprule\\textbf{", label, " (continued)} \\\\ \\midrule\\endhead"),
      "\\bottomrule\\endfoot",
      paste0("\\textbullet\\ \\parbox[t]{\\dimexpr\\linewidth-1em\\relax}{\\path{",
             names_k, "}\\par\\vspace{0.20em}}\\\\"),
      "\\end{longtable}"
    )
  })
  save_table_pdf(unlist(pathway_lists), file.path(out_dir, "ibd_displayed_pathways.pdf"))
  list(full = full, display = display)
}
