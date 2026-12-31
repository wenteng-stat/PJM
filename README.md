# A Personalized Joint Model with Two Genetic Indices for Tumor Response and Survival

[Read the manuscript and supplementary material (PDF)](PJM.pdf) · [Research code](code/README.md) · [Numerical checks](code/docs/validation.md)

Tumor response is observed after treatment begins. Can serial scans from earlier patients help compare regimens for a new patient using only information available at baseline?

We propose a personalized joint model (PJM) for longitudinal tumor measurements and survival. One genetic index describes how the treatment difference in tumor growth varies across patients. A second describes how the hazard comparison varies at a given tumor trajectory. Their contributions to the total conditional log hazard ratio can reinforce or offset each other.

The paper examines when a single score suffices to identify a benefit subgroup and how uncertainty in the estimated scores affects comparisons at individual patient profiles. We study both the conditional log hazard ratio and the difference in restricted mean survival time.

We illustrate the method in COMPASS, an observational study of advanced pancreatic cancer. For 40 patients with the KRAS major subtype, two cross-validation partitions gave similar average differences in 12-month restricted mean survival time (−1.149 and −1.105 months for FOLFIRINOX versus gemcitabine plus nab-paclitaxel). With an exploratory margin of half a month, the classifications differed for 19 patients. The two analyses favored opposite regimens for six of them. For the other 13, one analysis left the comparison undecided. These fitted associations do not establish which treatment would benefit an individual patient.

## Run the examples

The [R and C++ source code](code/README.md) includes the R13.1 estimation engine. The first example fits the model to a simulated sample and estimates both treatment contrasts and simultaneous intervals for four new baseline profiles.

With R, a C++ compiler and the [required packages](code/README.md#quick-start) installed, run these commands from the repository root.

~~~sh
cd code
Rscript --vanilla examples/quickstart.R
~~~

| Question | Script to run from `code/` | Manuscript |
| --- | --- | --- |
| Which variables enter the two indices? | `Rscript --vanilla examples/selection.R` | Section 3 |
| How much does search add after the initial paths compete? | `Rscript --vanilla examples/search.R 603` and `Rscript --vanilla examples/search.R 671` | Section 5.6 |
| Does a better fit imply fewer classification errors? | `Rscript --vanilla examples/figure.R search.png` | Appendix K |

The search example compares a single start with three competing starts, each with and without active directional search. The [figure](code/reference/search.png) shows the same two samples after a change of coordinates. Both searches improved the fitted objective. Classification error fell in one sample and rose in the other. We selected these samples to illustrate the distinction. Section 5.6 reports averages across the full experiment.

Version 0.1.0 reproduces selected numerical results using synthetic data. See the [interface guide](code/docs/guide.md) for input formats and the assumptions behind the intervals.

## Guide to the manuscript

| Topic | Section | Starts on page |
| --- | --- | ---: |
| Clinical motivation | 1 | 1 |
| The two indices and the treatment contrasts | 2 | 2 |
| Joint estimation, directional search and model selection | 3 | 11 |
| Inference and subgroup identification | 4 | 24 |
| Simulation studies | 5 | 34 |
| COMPASS analysis | 6 | 41 |
| Discussion | 7 | 48 |
| References | | 49 |
| Supplementary material | A–K | 51 |

The PDF includes a linked guide to the appendices. Patient records are not distributed with the manuscript.
