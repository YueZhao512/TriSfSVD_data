# Simulation study

## Run one method

Set the R working directory to this `simulation/` folder or the method's folder. For example, open [funCC.R](funCC/funCC.R) in RStudio. You can set the working directory using **Session → Set Working Directory → To Source File Location**.

1. Run section 1 to choose the datasets. The default is one replicate with 60 features, overlapping clusters, 40% missing observations and seed 1.
2. Run section 2 to define the fitting and evaluation functions.
3. Select the entire block in section 3 and click **Run**. Inspect `funCC_results$scores` in R or open `results/funCC/scores.csv`.

Use **Run** with selected lines (Ctrl+Enter on Windows or Linux, Cmd+Enter on macOS). **Source** loads settings and definitions only. You can also execute an individual script from a terminal in `simulation/` with `Rscript --vanilla funCC/funCC.R`.

| Method script | R packages | Other requirements |
|---|---|---|
| [funCC](funCC/funCC.R) | funData, MFPCA, fdapace, FunCC | A threshold warning can indicate that no further bicluster was found. |
| [funLBM](funLBM/funLBM.R) | funData, MFPCA, fdapace, funLBM, funFEM | The fit records unsuccessful candidates in `fit$grid`. |
| [MFPCA-Kmean](MFPCA-Kmean/MFPCA-Kmean.R) | funData, MFPCA, fdapace | — |
| [FPCA-BC](FPCA-BC/FPCA-BC.R) | fdapace | Java on PATH |
| [TriCluster](TriCluster/TriCluster.R) | funData, MFPCA, fdapace | A C++11 compiler. Set `CXX` if needed. |
| [Sparse CP](Sparse%20CP/Sparse%20CP.R) | fdapace | MATLAB or the included R solver |
| [Tri-SfSVD](Tri-SfSVD/Tri-SfSVD.R) | energy, irlba, Matrix, softImpute | The script loads the [bundled TriSfSVD 0.4.0 package](../TriSfSVD/TriSfSVD_0.4.0.tar.gz). |

### Run Tri-SfSVD

Keep `TriSfSVD/` and `simulation/` together under `code/`. In a fresh R session, open [Tri-SfSVD.R](Tri-SfSVD/Tri-SfSVD.R) and run the three sections in order. The script installs the local archive once in a temporary library for the session. Your regular R library stays unchanged. If another copy of TriSfSVD is already loaded, restart R first.

Use `n_cores <- 2L` for two workers or `n_cores <- 1L` for serial fitting. A single replicate fits four components on the full study grids and can take several minutes or longer. The script restores the random state saved with each dataset and uses the index grid of 40 time points. The overlap setting controls both sample and feature overlap.

Inspect `TriSfSVD_results$scores` or `results/Tri-SfSVD/scores.csv` for sample, feature, subinterval, bicluster and tricluster scores. Each replicate RDS includes the package fit in `$fit`, memberships in `$clusters`, the package version and the source archive checksum. To draw the panels from your runs, set `data_source <- "results"` in [RUN_plot.R](plot/RUN_plot.R) and use the same `data_folder` as in the method script.

### Sparse CP solver

Sparse CP uses MATLAB when detected and R otherwise. To select a solver, use `Sys.setenv(SPARSE_CP_BACKEND = "r")` or `Sys.setenv(SPARSE_CP_BACKEND = "matlab")` before fitting. Keep the solver fixed for comparisons because the random starts differ. The R solver was tested locally. The MATLAB driver still needs an end-to-end test.

## Choose or regenerate datasets

The [manifest](simulation%20data/provided/manifest.csv) lists 1,200 supplied datasets. Each has 100 subjects and 40 time points per feature. All method scripts use the same settings and read one RDS file per replicate. The following settings select the full study for a single method.

```r
data_folder <- "provided"
features <- c(60L, 200L, 1000L)
structures <- c("nonoverlap", "overlap")
missing_rates <- c(0.4, 0.6)
seeds <- 1:100
```

To generate your own copies using base R, open [generate_data.R](simulation%20data/generate_data.R). Choose the same settings and run sections 1–3 from `simulation/` or `simulation data/`. The script adds files to `simulation data/generated/` and checks any existing cases. In the method script, change `data_folder` to `"generated"`. Each selected case must already exist in that folder.

To check the default dataset after generation, run the following from `simulation/`.

```r
case <- "p60_overlap_mr40/p60_overlap_mr40_rep001.rds"
identical(readRDS(file.path("simulation data", "provided", case)),
          readRDS(file.path("simulation data", "generated", case)))
```

## Inspect results

Each method writes to its own folder under `results/`. The scripts keep completed replicates and add new ones. To refit an existing case, move its RDS and CSV pair out of the method's output folder before running it again.

| File in `results/<method>/` | Contents |
|---|---|
| `scores.csv` | Replicate scores read by the plotting script |
| `settings.csv` | Completed designs and seeds for each input folder |
| `summary.csv` | Statistics by design, input folder and evaluation level. A single replicate has no sample standard deviation. |
| `provided/<case>.rds` or `generated/<case>.rds` | Fit, memberships, scores, software versions and checksums for inputs and code |
| `provided/<case>.csv` or `generated/<case>.csv` | Scores for one fit |

The model receives the incomplete observations and design settings. [score.R](simulation%20data/functions/score.R) uses the true coefficients to evaluate the estimated clusters. The common `fscore` is the harmonic mean of relevance and recovery obtained from best Jaccard matches in both directions. For the supplied figure, `legacy_rule_fscore` uses mean best pairwise F1 over estimated clusters for MFPCA-Kmean, FPCA-BC and TriCluster. TriCluster also uses its recorded reference sets. The other methods use the bidirectional Jaccard calculation.

## Draw Figure 1

Open [RUN_plot.R](plot/RUN_plot.R) with the working directory set to `simulation/` or `simulation/plot/`. Install openxlsx, ggplot2 and cowplot. Run sections 1 and 2.

| Goal | Settings in section 1 |
|---|---|
| Recreate the [supplied figure](provided%20results/Figure1.pdf) directly from its [Excel workbook](provided%20results/Figure1_plot_data.xlsx) | `data_source <- "provided"` |
| Plot your fits to the supplied datasets | `data_source <- "results"` and `data_folder <- "provided"` |
| Plot your fits to regenerated datasets | `data_source <- "results"` and `data_folder <- "generated"` |

The supplied workbook and [CSV](provided%20results/Figure1_plot_data.csv) contain 19,200 scores, one per method, scenario, replicate and plotted evaluation level. To plot local results, the script reads `results/<method>/scores.csv` across available methods and selects one input folder. It writes Excel and CSV tables, reads back the workbook and draws the available sample, bicluster and tricluster panels. A single replicate appears as a point. Missing methods are omitted.

The default `score_column <- "legacy_rule_fscore"` follows the supplied figure's scoring conventions. Use `"fscore"` for the common Jaccard-based calculation on local fits. Each execution creates a new directory under `plot/output/`. The console prints the PDF path.

## Software credits

- FPCA-BC includes [Penalized Plaid](FPCA-BC/penalizedplaid/readme.txt) by Thierry Chekouo and Weka 3.6.10 from the University of Waikato. Keep both JARs together with [COPYING](FPCA-BC/penalizedplaid/COPYING). See Chekouo and Murua (2014), *The Penalized Biclustering Model and Related Algorithms*.
- [TriCluster](TriCluster/src/triCluster.cpp) is adapted from Zhao and Zaki (2005) under the included [Apache License 2.0](TriCluster/src/LICENSE). The adaptation removes an external timer, corrects deallocation and formatting, and guards iterator bounds. It preserves the original option parsing. The [minimum feature counts](TriCluster/thresholds.csv) are per-replicate tuning parameters. Numerical differences across systems can change the memberships.
- Sparse CP includes Genevera I. Allen's MATLAB routines and Tensor Toolbox 3.8. See the [source records](Sparse%20CP/vendor/sources.json) and [Tensor Toolbox license](Sparse%20CP/vendor/TensorToolbox-LICENSE.txt). The Allen source collection includes no separate license file.
