# Using PJM

[Start here](../README.md) · [Tests and reference values](validation.md)

## Prepare the training tables

Provide numeric, already coded features on the intended fitting scale. Learn any centering, scaling, imputation and factor coding from training observations alone. Apply the same transformation to future profiles. The interface does not infer factor groups or impute missing values. Set both tables on a common time scale.

| Table | Fields | Meaning |
| --- | --- | --- |
| Survival | `id`, `X`, `surv_time`, `event` | One row per subject, both arms coded 0/1, positive follow-up, event 1 or right censoring 0 |
| Survival | `Y1`, optionally `Y2` | Numeric baseline clinical variables |
| Survival | `W1`, `W2`, … | Numeric genetic columns with positive integer suffixes. Gaps are allowed. |
| Longitudinal | `id`, `time`, `Y` | At least one response per subject, at or before the end of follow-up. Pre-enrollment readings may have negative times. |

IDs must agree across tables. Use character strings or numbers consistently. The adapter assigns consecutive internal IDs in survival row order and sorts the readings by subject and time. The event grid has one positive jump per distinct death time. Tied events use their event counts.

~~~r
source("pjm.R")
s <- pjm$simulate(1L)
d <- pjm$data(s$data$surv_data, s$data$full_data)
cc <- pjm$control(knots = c(-.75, .75), boundary = c(-3.5, 3.5),
                  rho = 1, nodes = 7, tol = 1e-4, max_iter = 500)
fit <- pjm$fit(d, L = 1:2, S = c(1, 3), ctl = cc)
~~~

`L` and `S` are ordered **column suffixes**. Here the longitudinal index uses W1 and W2, and the survival index uses W1 and W3. A column may occur in both. The numerical direction and starting angle depend on the order. Interpret comparisons on the original profiles. The sign of a fitted loading alone need not be meaningful.

## Fit a fixed specification

The supported links are `"slope"`, `"value"` and `c("value","slope")`. The measurement basis is (1, t). The static treatment function has a cubic B-spline basis of dimension four plus the number of interior knots. Use `numeric(0)` for no interior knots. The outer polynomial pieces continue beyond the boundaries. The function evaluation returns an extrapolation flag. The fit uses a second-derivative roughness penalty with weight `rho`.

For a fixed slope fit with two survival columns, `strategy="auto"` selects P1. Elsewhere it selects S0. Other strategies outside that scope raise an error.

| Strategy | Initial paths | After convergence |
| --- | --- | --- |
| S0 | One ordinary path, 45° for two survival columns | Retain eligible fit |
| S1 | Same start as S0 | Search once |
| P0 | 45°, 135°, −45°, at most 11 sweeps each | Continue the leading prefix, retaining eligible early endpoints |
| P1 | Same competition as P0 | Search once from the retained endpoint |

For the search, 36 coarse directions, the current direction and at most one refined direction share a refreshed posterior. The refinement is local to the best coarse **conditional** proposal. The ranking uses the penalized **observed** objective F. Check `fit$scan` for each trial's angle, conditional gain `lb`, posterior divergence `KL`, observed gain `gain` and validity. Numerically, gain equals lb + KL. A restart requires a directly verified improvement greater than 0.1 on the total F scale, with a gain discrepancy below 1e−6. Restart from the entire trial state. Replace the incumbent only with an eligible endpoint of strictly higher F.

`max_iter` (12–500) includes the winning prefix. A triggered restart gets a separate limit of the same size. `gem_E` for a fixed strategy counts all GEM E-steps, including discarded prefixes. It excludes the posterior refresh and direct objective checks. `fit$prefix`, `fit$selected_angle`, `fit$status`, `fit$trial` and `fit$diagnostics` describe the path. `restarted` indicates that a restart was attempted. Only status `replaced` indicates acceptance. A positive `gap` flags a better checked feasible value than the retained eligible fit. It gives no global optimality guarantee.

The compact fit includes coefficients, jump heights and times, log likelihood, F, residuals, GIC when available and a full working covariance when the information calculation succeeds. Raw training frames and per-subject score matrices are omitted. Treat fits from sensitive studies as private, since jumps and other quantities still describe the source data. Inspect `postfit_errors` if information is unavailable.

## Predict from baseline and assess uncertainty

~~~r
new <- s$profiles[1:4, ]
est <- pjm$effects(fit, new, time = 12, horizon = 12,
                   h_margin = 0, d_margin = .5, nodes = 15)
ci <- pjm$intervals(fit, new, method = "gaussian", level = .95,
                    draws = 20000L, seed = 101L)
~~~

Prediction needs only the training clinical columns and selected W columns. Extra columns are ignored. The returned row order follows `new`. All comparisons use arm 1 relative to arm 0.

| Quantity | Interpretation |
| --- | --- |
| `U`, `V` | Longitudinal and survival scores |
| `static`, `trajectory`, `H` | The two additive terms and their sum, the total conditional log hazard ratio at `time` with a common latent deviation |
| `R0`, `R1`, `D` | Arm-specific restricted means through `horizon` and R1 − R0 in the same units as time |
| `survival0`, `survival1` | Marginal survival at the horizon under each arm |
| `H_group`, `D_group` | Plug-in decisions from −H and D, with separate nonnegative margins |
| `extrapolated` | Survival score outside the prespecified spline boundaries |

A benefit score strictly above its margin favors arm 1. A score strictly below the negative margin favors arm 0. Other values are undecided. For a slope link H is constant over time. RMST uses the fitted Gaussian prior for a new patient, common nodes in both arms and exact integration of each conditional survival step function. Defaults use months. Adjust the horizon, time and margins together when changing units.

`intervals()` returns limits on H and D in their original signs. Membership columns apply the benefit signs. For the benefit interval [L, U] and margin d, arm 1's inner and outer tests are L > d and U > d. Arm 0 uses U < −d and L < −d. A band contained in [−d, d] gives `small`. Other ambiguous bands give `unresolved`. A point estimate can favor an arm while the band is unresolved.

- `pointwise` reports separate normal intervals.
- `bonferroni` and `gaussian` use one family comprising both contrasts for every supplied row. Gaussian calibration simulates a common parameter perturbation for all targets, preserving their correlations. Predefine the family and specify all profiles in one call.
- Gradients include both direction tangents, the covariance and the log jumps where relevant. The inverse uses full penalized observed information on the total scale. Inference stops for a missing covariance or a zero first-order standard error. It conditions on the specification and omits variability from screening, preprocessing, numerical search and choice of smoothing. Intervals after selection are descriptive.

## Screen features and compare refits

~~~r
grid <- expand.grid(lambda_L = c(5,40), lambda_S = c(2.5,15))
path <- pjm$screen(d, L = 1:4, S = 1:4, grid = grid)
chosen <- pjm$select(d, path, delta = 2,
                      specifications = list(pjm$control(rho = .5), pjm$control(rho = 1)))
chosen$grid
chosen$best
~~~

Screening holds the link, basis, quadrature and smoothing fixed. The default path crosses longitudinal weights 5, 15 and 40 with survival weights 2.5, 10, 15 and 40. Omitting L or S uses all W columns for that index. Avoid supplying linearly dependent alternative codings as separate candidates. A cold start is run for each cell. If another cold endpoint is eligible, the best one at the target penalty supplies a warm start. The higher target F wins, favoring cold on an exact tie.

Absolute loadings above 1e−4 define the support. For support sizes sL and sS and n subjects, `PS-BIC = -2 logLik + log(n) (sL + sS - 2)`. Here logLik is the unpenalized log likelihood evaluated at the penalized estimate. The best representative per support pair is retained. The full path, distinct supports and attempt log are in `grid`, `supports` and `attempts`.

`select()` retains distinct supports within the specified PS-BIC window on each path. It fits each new model with no directional penalty using a cold start and the restricted screening start. The larger F wins, favoring the screening start on an exact tie. A missing GIC on that fit remains missing. GIC uses the centered scores and the penalized observed information without an added ridge. The finite minimum across refits determines `best` and `fit`. Check `complete` and the failure logs. If no candidate has a usable GIC, `best` and `fit` are NULL.

To compare associations pass a list of paths, one per link, from the same training data. Supply distinct refit controls at a common quadrature order. The numeric-column example omits the study-specific completion of categorical factors and the full COMPASS grid. No directional search runs during this step.

## Where the methods live

| Manuscript | Source |
| --- | --- |
| Sections 2 and 3, joint GEM and curvature | [R updates](../engine/kernel/engine.R), [C++ likelihood and information](../engine/kernel/joint.cpp) |
| Algorithm 2 and Appendix H | [Competition and eligibility](../engine/adapter.R), [trials and ranking](../engine/direction.R), [search blocks](../engine/kernel/block.cpp) |
| Section 3, model selection | [Selection paths](../R/selection.R), [criteria](../engine/kernel/criteria.R) |
| Section 4 | [Contrasts](../R/prediction.R), [step integration](../R/areas.cpp), [profile gradients and intervals](../R/inference.R) |
| Section 5.6 and Appendix K | [Generator](../R/simulation.R), [paired evaluation](../R/comparison.R) |
