# Validation and numerical reproduction

[Overview](../README.md) · [Interface](guide.md)

## Environment

The release was built and run on x86-64 Linux with R 4.5.0, GNU g++ 14.2.0, Rcpp 1.0.14, RcppArmadillo 14.4.2-1 and statmod 1.5.0. It also uses splines, parallel, tools and standard R libraries. Use an R installation with development headers, a working RcppArmadillo toolchain and the BLAS, LAPACK and Fortran runtime libraries it links against. No cluster scheduler, study database or external service is needed. The PNG example uses R graphics with PNG support.

To check a local setup and compile the four C++ files before analysis, start in the directory containing `pjm.R`.

~~~r
source("pjm.R")
sapply(c("Rcpp","RcppArmadillo","statmod"), function(x) as.character(packageVersion(x)))
pjm$build()
sessionInfo()
~~~

For repeated runs in a POSIX shell, the following settings use one computational thread and a cache created for this shell. Close all running R jobs before removing a cache. Use separate caches for concurrent builds.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PJM_CACHE="$(mktemp -d)"
Rscript --vanilla examples/quickstart.R
Rscript --vanilla tests/run.R
Rscript --vanilla tests/run.R --extended
Rscript --vanilla tests/replay.R
~~~

The first command that fits a model compiles C++ on demand. In one clean Linux test, compilation plus the quick start took about 78 seconds. With the cache present the short test took about 9 seconds. Runtime depends on the compiler, hardware, BLAS and sample. Only Linux was tested for this release.

## What the checks establish

1. The short test uses a deterministic 160-subject fixture with tied events, two clinical variables, asymmetric knots and nine quadrature nodes per latent coordinate. It exercises the replacement gate, direction updates, right-continuous integration, profile derivatives, duplicate targets and invalid inputs.
2. The extended test adds current value, value plus slope, a singleton survival support and the four-cell screening example. In that example both retained support pairs enter two smoothing settings. The minimum GIC was about 4675.279. Its selected survival columns were W1, W2 and W3. The training truth uses W1 and W3.
3. During release validation, 6,048 analytic gradient entries across five fitted examples were compared with central differences, including log jumps, directions and off-diagonal covariance. The maximum absolute difference divided by one plus the absolute analytic derivative was below 5e−8. The derivative test uses a 2e−5 tolerance to allow for numerical variation.
4. The replay test regenerates the data, refits the paired strategies, evaluates them on the independent panel and only then loads the 12 archived summary rows. It checks status, starting direction, E-step count, both classification rates, angular error, trial gains, F and prediction losses. The numerical tolerances are 1e−6 in the reported units and 1e−4 degrees for the axis. Discrete decisions are checked exactly. In the release test, the largest absolute endpoint F discrepancy was below 4e−12.
5. An additional release check compared the 12 sets of profile predictions against the original simulation exports. The maximum absolute difference across H, both restricted means and D was below 5e−8. Those full archives are omitted. The public test uses [summary rows](../reference/search.csv).

Finite differences and agreement with selected records check implementation. They do not establish nominal coverage after model selection, global convergence or average performance.

## From Section 5.6 to the replay

The generator uses L'Ecuyer-CMRG with root seed 311226014. Stream numbers 1–1,000 index training samples and stream 1,001 generates the fixed independent panel. Each training draw uses the first 245 of 500 simulated rows. Covariates, assignment, latent innovations, death time, censoring and measurement noise follow the original draw order. The W suffixes have a gap at 13 for compatibility. There are 14 original genetic columns.

In the partial cancellation experiment the true scores are U = 0.8 W1 + 0.6 W2 and V = 0.8 W1 − 0.6 W3. The slope transformation combines the original intercept and slope with weights 0.4 and 3.9 and divides by 5.9. The true hazard is constant conditional on the latent trajectory. True RMST integrates the conditional exponential survival curve analytically in time, then uses 45 nodes for its scalar Gaussian log-risk deviation. The result agreed with the archived bivariate and time quadrature to within 4e−14 months on this panel.

- `original` uses survival columns W1 and W3. The four strategies S0, S1, P0 and P1 correspond to OS-02.
- `sumdiff` uses W16 = (W1 + W3)/√2 and W17 = (W1 − W3)/√2. The longitudinal columns are unchanged. OS-03 compared P0 with P1 on the same samples. Use `pjm$compare(pjm$simulate(603,"sumdiff"), branches="P")` to reproduce that pair.
- The two sample IDs were selected to illustrate the search mechanism. The gain from the leading observed proposal is positive despite a negative conditional gain. For 0603 the refit reduces loss, whereas for 0671 it increases loss. Average effects require all paired samples.

At each strategy the summary reports F, axis error in degrees after mapping back to the original coordinates, trial changes in conditional and observed objectives, integrated mean squared error in H, H sign error, D classification error and regret. Error rates are proportions. The classification margin is 0.5 month. Regret uses a separate zero threshold and reports mean months lost relative to the best arm under the generating model. The change table counts corrected and introduced errors on the same 2,048 profiles. A move between two wrong classes can change a label without changing the error count.

## Independent engine tests

The files under `engine/` retain the R13.1 implementation and its original synthetic checks. The public loader registers C++ exports in a local R environment and resolves paths relative to the source tree. It avoids hardware-specific substitutions used to accelerate the study batch jobs. The production engine itself is unchanged.

Run the following from the code directory. The last three commands demonstrate recovery in separate processes using the same fresh private directory. These tests use generated inputs only.

~~~sh
cd engine
export R13_CACHE="$(mktemp -d)"
Rscript --vanilla tests/test.R --integration
Rscript --vanilla tests/accept.R
trial="$(mktemp -d)"
Rscript --vanilla tests/recovery.R prepare "$trial"
Rscript --vanilla tests/recovery.R finish "$trial"
Rscript --vanilla tests/recovery.R retry "$trial"
~~~

The 60 engine checks, 24 acceptance checks and three-process recovery sequence passed in the tested environment. The recovery check charged 37 GEM E-steps for the initial stage, eight for the search restart and zero new steps for the final replay. It also exercised changed inputs, interrupted claims and corrupted records. Use the optional journal only with trusted private directories. Checkpoints can contain inputs. The public interface uses in-memory state and never reads a checkpoint.

## Boundaries of the release

This version contains the dual-index numerical implementation and selected synthetic demonstrations. The one-index comparators, the complete Monte Carlo study, preprocessing of COMPASS records, the clinical selection protocol and the full manuscript figure pipeline are outside this distribution. It does not implement every basis and association allowed by the general theory. The general input interface assumes numeric features and a linear trajectory.
