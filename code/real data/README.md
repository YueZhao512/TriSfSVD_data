# Tri-SfSVD real data analyses

In RStudio, open a script in [ibd](ibd/) or [eeg](eeg/). Select **Session → Set Working Directory → To Source File Location**. Run one section at a time with **Run**.

- **Fit the model** — Run `01_fit.R` in a fresh R session. The fit is saved in `results/fit.RData`.
- **Make figures and tables** — Run `02_analysis.R`. Select the supplied fit or your own fit with the corresponding `load()` line in section 2. PDFs go to `figures and tables/`.

## Dependencies

```r
install.packages(c("energy", "softImpute", "ggplot2", "Matrix", "irlba"))
```

PDF output requires `pdflatex` on the system path.
