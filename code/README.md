# PJM · R and C++ research code

**A Personalized Joint Model with Two Genetic Indices for Tumor Response and Survival**

Version 0.1.0 includes the R13.1 estimation engine and a source interface for two treatment arms. Fit a joint model to serial tumor measurements and survival times, then compare the arms at new baseline profiles. One genetic index modifies the treatment difference in tumor growth. A second modifies the hazard contrast at a given trajectory.

## Quick start

Use R with development headers, a C++ toolchain configured for R, and BLAS and LAPACK. The tested configuration is R 4.5.0, Rcpp 1.0.14, RcppArmadillo 14.4.2-1 and statmod 1.5.0 on 64-bit Linux. The engine uses `tools::sha256sum`. The [environment notes](docs/validation.md) give exact checks.

Install the three additional packages once if needed.

~~~r
install.packages(c("Rcpp", "RcppArmadillo", "statmod"))
~~~

From the directory containing `pjm.R`, start a fresh R session and run

~~~r
source("pjm.R")
s <- pjm$simulate(1L)
fit <- pjm$fit(s$data, L = s$L, S = s$S)
new <- head(s$profiles, 4)
pjm$effects(fit, new)[c("H", "D", "H_group", "D_group")]
pjm$intervals(fit, new, method = "gaussian")$D
~~~

The first fit compiles the native routines. No network connection is needed once dependencies are installed. Only the object `pjm` is added by the loader. The simulation has 245 training subjects and an independent panel of 2,048 baseline profiles. This example supplies the two sets of active features. The selection example below estimates them from candidate features.

For the first new profile, the conditional log hazard ratio at month 12 is approximately 0.281. The difference in 12-month restricted mean survival time (RMST) is about −0.762 months. Both point estimates favor arm 0. The joint intervals leave this comparison unresolved. See [interpretation and input format](docs/guide.md) for the sign conventions and inferential limits.

## Run the examples

Run these commands from the same directory. Each script can run independently.

| Command | What to inspect |
| --- | --- |
| `Rscript --vanilla examples/quickstart.R` | The three prefixes, selected fit, two components of the log hazard ratio, RMST and simultaneous intervals |
| `Rscript --vanilla examples/selection.R` | Projection screening, deduplication by support, two refit starts and GIC |
| `Rscript --vanilla examples/search.R 603` | Four strategies on the same sample, including a restart from a trial with negative conditional gain |
| `Rscript --vanilla examples/search.R 671` | A higher training objective accompanied by higher prediction losses |
| `Rscript --vanilla examples/figure.R search.png` | Refit both examples under the alternate coding and draw the figure below |
| `Rscript --vanilla tests/run.R` | A deterministic integration test with ties, derivatives, intervals and input checks |
| `Rscript --vanilla tests/replay.R` | Reproduce 12 strategy rows from the two archived experiments |

To reuse compiled routines across sessions set `PJM_CACHE` to a private, writable directory. Otherwise each fresh process uses its own temporary directory. No compiled binaries are distributed.

## Active directional search

Three short GEM paths compete for continuation. At the retained endpoint the search fits a separate interaction curve and hazard jumps for each trial direction. Its conditional gain can be negative even when the penalized observed likelihood increases. The search therefore ranks valid trials by the observed objective and checks the leading trial directly before restarting.

![Two slope refits after prefix competition. The selected trial has a negative conditional gain and a positive observed gain in each. Final RMST misclassification falls for sample 0603 and rises for sample 0671.](reference/search.png)

The figure uses the sum and difference of the two survival features. We chose these two samples to show opposite changes in prediction error. They do not estimate average performance. In the 1,000 paired training samples with this coding, 13 fits restarted after prefix competition. The average reduction in RMST classification error was 0.098 percentage points (paired MCSE 0.065). Section 5.6 and Appendix K give the full comparisons.

## Scope

- The public interface covers a linear random intercept and slope trajectory, two distinct indices, a cubic survival interaction, one or two numeric clinical covariates, and slope, current value or both as association features.
- Prefix competition and active directional search require a fixed slope model with two survival features. Screening and GIC comparison use ordinary GEM fits.
- All examples use generated data. No COMPASS patient records, clinical fits, private checkpoints or full study batch jobs are included. This release provides selected numerical reproductions. It does not regenerate all manuscript results.
- These methods estimate model-based contrasts. The exploratory half-month margin has no clinical validation. The examples are for statistical research.

[Function guide](docs/guide.md) · [Numerical checks and replication](docs/validation.md) · [Archived test values](reference/search.csv)
