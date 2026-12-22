compile_pdf <- function(document, file, passes = 1, image = NULL) {
  if (!is.null(image)) image <- normalizePath(image, mustWork = TRUE)
  file <- file.path(normalizePath(dirname(file)), basename(file))
  work <- tempfile("table-")
  dir.create(work)
  old <- setwd(work)
  on.exit({
    setwd(old)
    unlink(work, recursive = TRUE)
  })

  if (!is.null(image)) file.copy(image, "figure.png")
  writeLines(document, "output.tex")
  for (i in seq_len(passes)) {
    log <- system2("pdflatex", c("-no-shell-escape", "-halt-on-error", "-interaction=nonstopmode", "output.tex"),
                   stdout = TRUE, stderr = TRUE)
    if (!is.null(attr(log, "status"))) stop(paste(tail(log, 15), collapse = "\n"))
  }
  if (!file.copy("output.pdf", file, overwrite = TRUE)) stop("Cannot write ", file)
}

save_table_pdf <- function(body, file, number = NULL, manuscript = FALSE) {
  preamble <- c(
    "\\documentclass[12pt]{article}",
    "\\usepackage{amsmath,array,booktabs,caption,multirow,xcolor}",
    "\\usepackage{longtable,ragged2e,url}",
    "\\pagestyle{empty}",
    "\\addtolength{\\textwidth}{1.5in}",
    "\\addtolength{\\textheight}{1.3in}",
    "\\addtolength{\\oddsidemargin}{-.75in}",
    "\\addtolength{\\topmargin}{-.8in}"
  )
  if (manuscript) {
    preamble <- c(preamble, "\\frenchspacing\\setlength{\\textwidth}{6.5in}",
                  "\\setlength{\\arrayrulewidth}{0.5pt}",
                  "\\renewcommand{\\small}{\\fontsize{9}{10}\\selectfont}",
                  "\\renewcommand{\\scriptsize}{\\fontsize{6}{8}\\selectfont}")
  }
  if (!is.null(number)) {
    preamble <- c(preamble, "\\usepackage[active,tightpage]{preview}", "\\setlength{\\PreviewBorder}{8pt}")
    if (number == 10) preamble <- c(preamble, "\\captionsetup{skip=6pt}")
    body <- c("\\begin{preview}\\begin{minipage}{\\textwidth}",
              "\\captionsetup{type=table,font=normalsize}\\centering",
              sprintf("\\setcounter{table}{%d}", number - 1), body,
              "\\end{minipage}\\end{preview}")
  }
  document <- c(preamble, "\\begin{document}", body, "\\end{document}")
  compile_pdf(document, file, passes = if (is.null(number)) 2 else 1)
}
