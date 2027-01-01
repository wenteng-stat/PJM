# A Personalized Joint Model with Two Genetic Indices for Tumor Response and Survival

**Wen Teng**<sup>1</sup>, **Laurent Briollais**<sup>1,2&#42;</sup>, and **Bingshu E. Chen**<sup>3</sup>

<sup>1</sup> Lunenfeld-Tanenbaum Research Institute, Sinai Health, Toronto, Ontario, Canada<br>
<sup>2</sup> Division of Biostatistics, Dalla Lana School of Public Health, University of Toronto, Toronto, Ontario, Canada<br>
<sup>3</sup> Department of Public Health Sciences and Canadian Cancer Trials Group, Queen’s University, Kingston, Ontario, Canada

<sup>&#42;</sup> **Corresponding author** &nbsp; Laurent Briollais · [laurent@lunenfeld.ca](mailto:laurent@lunenfeld.ca)

[Read the manuscript and supplementary material (PDF)](PJM.pdf) · [LaTeX source](latex/) · [Research code](code/README.md) · [Numerical checks](code/docs/validation.md)

Serial scans show how a tumor responds, yet the regimen must be chosen before that response can be observed. How can scans from earlier patients help us compare treatments for a new patient whose only available information is a baseline clinical and genetic profile?

We propose a personalized joint model (PJM) for longitudinal tumor measurements and survival. One genetic index describes how the treatment difference in tumor growth varies across patients. A second describes how the hazard comparison varies at a given tumor trajectory. Their contributions to the total conditional log hazard ratio can reinforce or offset each other.

The paper examines when a single score suffices to identify a benefit subgroup and how uncertainty in the estimated scores affects comparisons at individual patient profiles. We study both the conditional log hazard ratio and the difference in restricted mean survival time.

In simulations where the two contributions partly offset each other, using separate indices after variable screening reduced the error rate in estimating the sign of the month-12 log hazard ratio from 35.1% to 26.5%. Mean squared error averaged over the first 12 months changed little. In a separate setting where the true directions coincided, estimating a second direction increased sign errors from 7.6% to 9.2%.

To isolate the contribution of the scans, we gave two estimators the same survival and censoring records. Only one used the training patients’ scans. With the genetic directions, association coefficients, variance components and basis functions known, the scans improved estimation even when the indices shared no markers.

We illustrate the method in COMPASS, an observational study of 245 patients with advanced pancreatic cancer. For the 40 patients with the KRAS major subtype, two complete sets of out-of-fold predictions gave similar average differences in 12-month restricted mean survival time (−1.149 and −1.105 months for FOLFIRINOX versus gemcitabine plus nab-paclitaxel). With an exploratory margin of half a month, the classifications differed for 19 patients. The two analyses favored opposite regimens for six of them. For the other 13, one analysis left the comparison undecided. These fitted associations do not establish which treatment would benefit an individual patient.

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
| Inference and subgroup identification | 4 | 25 |
| Simulation studies | 5 | 34 |
| Treatment comparisons after variable screening | 5.4 | 37 |
| What the scans contribute during training | 5.5 | 38 |
| When active directional search helps | 5.6 | 40 |
| COMPASS analysis | 6 | 41 |
| Discussion | 7 | 48 |
| References | | 49 |
| Supplementary material | A–K | 51 |
| Simulation methods and additional results | K | 175 |
| Screening in nested samples | K.6 | 180 |
| Separating directional search from the choice of start | K.14 | 188 |
| Trials with negative conditional gain | K.15 | 189 |
| Sensitivity to equivalent feature coding | K.16 | 190 |
| Choosing a specification after screening | K.17 | 191 |
| A single active survival marker | K.18 | 192 |

The PDF includes a linked guide to the appendices. Patient records are not distributed with the manuscript.
