# TriSfSVD data and reproducible analyses

Download and extract the repository, then keep the three folders inside [code](code/) together. The complete study includes 1,200 simulated datasets and takes about 8.9 GB after extraction. The scripts use relative paths and the bundled [TriSfSVD 0.4.0](code/TriSfSVD/) package.

Use R 4.1 or later. Start a fresh R session, open a script in RStudio, select **Session → Set Working Directory → To Source File Location**, and run its sections in order with **Run**.

| Task | Script | Default |
|---|---|---|
| Draw Figure 1 | [RUN_plot.R](code/simulation/plot/RUN_plot.R) | Use the supplied scores |
| Run Tri-SfSVD | [Tri-SfSVD.R](code/simulation/Tri-SfSVD/Tri-SfSVD.R) | 60 features, overlapping clusters, 40% missing, seed 1 |
| Reproduce IBD or EEG figures and tables | [IBD](code/real%20data/ibd/02_analysis.R) · [EEG](code/real%20data/eeg/02_analysis.R) | Use the supplied fit |
| Fit the real data | [IBD](code/real%20data/ibd/01_fit.R) · [EEG](code/real%20data/eeg/01_fit.R) | Save a new fit to the study's `results/` folder |

Install the R packages for these tasks once.

```r
install.packages(c("energy", "irlba", "Matrix", "softImpute", "ggplot2", "cowplot", "openxlsx"))
```

For the real data tables, make sure `pdflatex` is on your system path. To analyze your own fit, switch the two `load()` lines for the fit in section 2 of `02_analysis.R`. Running the analysis replaces the PDFs it generates.

See the [simulation guide](code/simulation/README.md) for all seven methods, additional dependencies, full study settings, and plotting your own results. The [real data guide](code/real%20data/README.md) describes both analyses.

## Data sources

- IBD analysis inputs were prepared from the [IBD Multi'omics Database](https://ibdmdb.org/downloads/) using the preprocessing described by [Liu et al.](https://arxiv.org/abs/2503.13372v1).
- The EEG analysis uses processed S1 recordings from Henri Begleiter's [EEG Database](https://doi.org/10.24432/C5TS3D), UCI Machine Learning Repository, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
