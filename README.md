# ModRare
 
<!-- badges: start -->
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![R](https://img.shields.io/badge/R-%3E%3D%203.5-blue.svg)](https://www.r-project.org/)
[![Paper](https://img.shields.io/badge/BMC%20Genomics-10.1186%2Fs12864--026--13518--9-blue.svg)](https://doi.org/10.1186/s12864-026-13518-9)
<!-- badges: end -->
 
**Enrichment Protocol for Rare Modifications.**
 
ModRare is a robust statistical pipeline for classifying probabilistic data and
identifying rare modifications (such as RNA or DNA modifications). It applies
dynamic, beta-distribution-based enrichment cutoffs, handles noisy probability
matrices, and provides bimodal thresholding alongside diagnostic visualization
tools.
 
ModRare is described in our paper in *BMC Genomics*:
[Prioritizing rare Dorado modified basecalling with ModRare](https://doi.org/10.1186/s12864-026-13518-9).
It works as an add-on to [Modkit](https://github.com/nanoporetech/modkit),
recovering rare modified basecalls that Modkit's default threshold estimation
misses.
 
For the underlying distribution-fitting methodology, see Delignette-Muller and
Dutang (2015), *Journal of Statistical Software*
([doi:10.18637/jss.v064.i04](https://doi.org/10.18637/jss.v064.i04)).
 
## Installation
 
Install the development version from GitHub:
 
```r
# install.packages("remotes")
remotes::install_github("ZaneJcYu/ModRare")
```
 
This will pull in the required dependencies (`fitdistrplus`, `data.table`, and
base packages) automatically.
 
Once the CRAN release is live, you will also be able to install with:
 
```r
install.packages("ModRare")
```
 
## Quick start
 
The fastest way to run the whole workflow is `run_pipeline()`, which builds an
enrichment protocol, applies it, and returns per-label thresholds with
diagnostic plots.
 
```r
library(ModRare)
 
# A toy probability matrix: each row sums to ~1 across modification classes.
set.seed(1)
n <- 500
df <- data.frame(
  a       = c(runif(50, 0.6, 0.95), runif(n - 50, 0, 0.2)),   # a rare "enriched" class
  `17596` = runif(n, 0, 0.3),
  `69426` = runif(n, 0, 0.3),
  check.names = FALSE
)
df$canonical <- pmax(1 - rowSums(df), 0)
 
thresholds <- run_pipeline(
  df,
  sample_beta_size  = 200,
  sample_beta_times = 50,
  threshold_method  = "fpr",   # or "bimodal"
  fpr               = 0.05
)
 
thresholds
```
 
## Typical workflow (step by step)
 
If you want more control, use the building blocks directly:
 
```r
library(ModRare)
 
# 1. (Optional) read a modkit per-read TSV into a wide probability matrix
#    df <- read_tsv("reads.tsv")
 
# 2. Learn cutoffs on a reference dataset
protocol <- build_enrichment_protocol(df, verbose = TRUE)
 
# 3. Apply the protocol to get per-row predictions
pred <- apply_enrichment_protocol(df, protocol, verbose = TRUE)
head(pred)
 
# 4. Inspect a bimodal threshold and visualize it
thr <- find_bimodal_threshold(pred$pred_prob[pred$pred == "canonical"],
                              pred$pred_prob[pred$pred == "a"])
plot_threshold_diagnostic(
  pred$pred_prob[pred$pred == "canonical"],
  pred$pred_prob[pred$pred == "a"],
  thresh = thr
)
```
 
## Function reference
 
| Function | Purpose |
|----------|---------|
| `run_pipeline()` | End-to-end wrapper: build protocol, apply it, return thresholds + plots. |
| `build_enrichment_protocol()` | Learn sequential beta-mean cutoffs on a reference data frame. |
| `apply_enrichment_protocol()` | Apply a protocol to produce per-row predictions. |
| `infer_enrich_list_until_comparable()` | Automatically infer the enrichment column order. |
| `sample_beta()` | Fit Beta distributions by repeated subsampling. |
| `beta_cutoff()` | Compute the beta-mean cutoff used by the protocol. |
| `find_bimodal_threshold()` | Find the intersection (or midpoint) threshold between two distributions. |
| `plot_threshold_diagnostic()` | Overlay two distributions with a threshold line. |
| `read_tsv()` | Read a modkit per-read TSV into a wide probability matrix. |
 
See the individual help pages (e.g. `?build_enrichment_protocol`) for full
argument documentation.
 
## Input data format
 
ModRare expects a data frame of probabilities where each numeric column is a
modification class and each row is an observation (e.g. a read or site).
A `canonical` column (probability of no modification) is added automatically if
absent, computed as `pmax(1 - rowSums(mod_columns), 0)`. An optional `idx`
column is used internally to track rows and is created if missing.
 
## Citation
 
If you use ModRare in your research, please cite:
 
> Yu J, Wang Z, Xia Q, Liu Z, Fan Q, Sun X, Ding H. Prioritizing rare Dorado
> modified basecalling with ModRare. *BMC Genomics* (2026).
> [doi:10.1186/s12864-026-13518-9](https://doi.org/10.1186/s12864-026-13518-9)
 
BibTeX:
 
```bibtex
@article{yu2026modrare,
  title   = {Prioritizing rare Dorado modified basecalling with ModRare},
  author  = {Yu, Jincheng and Wang, Ziyuan and Xia, Qini and Liu, Ziyang and
             Fan, Qingyuan and Sun, Xiaoxiao and Ding, Hongxu},
  journal = {BMC Genomics},
  year    = {2026},
  doi     = {10.1186/s12864-026-13518-9},
  url     = {https://doi.org/10.1186/s12864-026-13518-9}
}
```
 
You can also get this from R with `citation("ModRare")`.
 
## License
 
MIT © 2026 Jincheng Yu. See [LICENSE](LICENSE).
 
