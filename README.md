# A Personalized Joint Model with Two Genetic Indices for Tumor Response and Survival

**Wen Teng**<sup>1</sup>, **Laurent Briollais**<sup>1,2&#42;</sup>, and **Bingshu E. Chen**<sup>3</sup>

<sup>1</sup> Lunenfeld-Tanenbaum Research Institute, Sinai Health, Toronto, Ontario, Canada<br>
<sup>2</sup> Division of Biostatistics, Dalla Lana School of Public Health, University of Toronto, Toronto, Ontario, Canada<br>
<sup>3</sup> Department of Public Health Sciences and Canadian Cancer Trials Group, Queen’s University, Kingston, Ontario, Canada

<sup>&#42;</sup> **Corresponding author** &nbsp; Laurent Briollais · [laurent@lunenfeld.ca](mailto:laurent@lunenfeld.ca)

[Manuscript and supplementary material (PDF)](PJM.pdf) · [LaTeX source](latex/) · [Research code](code/README.md) · [Numerical checks](code/docs/validation.md)

## Abstract

In cancer studies, repeated measurements of tumor size provide information on patients’ responses to treatment. However, when selecting an initial treatment for a new patient, information on the patient’s tumor response is not yet available. Motivated by the COMPASS study of patients with advanced pancreatic cancer, we propose a personalized joint model for comparing survival under different treatments based on a patient’s baseline clinical and genetic characteristics. The proposed model incorporates separate genetic indices in the longitudinal and survival submodels, allowing the genetic factors associated with treatment differences in tumor response to differ from those associated with treatment differences in mortality for a given tumor trajectory.

We investigate circumstances under which a single genetic index is sufficient for subgroup identification, even when both indices are required to estimate the magnitude of the treatment difference. In simulation studies with a common survival model, incorporating tumor measurements from previously treated patients improved estimation of treatment differences. Compared with a common genetic index, separate indices improved subgroup identification particularly when their contributions to the treatment comparison partially offset each other.

In our primary analysis of the COMPASS data, the estimated differences in restricted mean survival time favored gemcitabine plus nab-paclitaxel over FOLFIRINOX on average among patients with the KRAS major subtype. However, considerable uncertainty remained regarding the preferred treatment for individual patients.

## Guide to the manuscript

The [PDF](PJM.pdf) contains the article and references on pages 1–49 and the supplementary material on pages 50–196. The appendix guide on page 50 links to each of the eleven appendices.

| Topic | Section | Starts on page |
| --- | --- | ---: |
| Introduction | 1 | 1 |
| Personalized joint model | 2 | 3 |
| Joint estimation and model selection | 3 | 11 |
| Treatment effect estimation and subgroup identification | 4 | 23 |
| Simulation studies | 5 | 32 |
| Treatment comparisons following variable screening | 5.4 | 34 |
| Contribution of tumor measurements to estimation | 5.5 | 36 |
| Influence of initialization and active directional search | 5.6 | 38 |
| Tumor response and survival in COMPASS | 6 | 39 |
| Discussion | 7 | 45 |
| References |  | 47 |
| Supplementary material | A–K | 50 |
| Additional analyses of COMPASS | I | 157 |
| Simulation methods and additional results | K | 179 |
| Screening in nested samples | K.6 | 184 |
| Separate contributions of initialization and search | K.14 | 192 |
| Screening candidates by the conditional gain | K.15 | 193 |
| Sensitivity to equivalent coding of the genetic variables | K.16 | 194 |
| Choosing a specification after screening | K.17 | 195 |
| A single active survival marker | K.18 | 196 |

The [LaTeX instructions](latex/README.md) describe how to compile the article and supplementary material together. The main file is [PJM_Integrated.tex](latex/PJM_Integrated.tex).

## Run the examples

The [R and C++ source code](code/README.md) includes the R13.1 estimation engine. The first example fits the model to a simulated sample and estimates both treatment contrasts and simultaneous intervals for four new baseline profiles.

With R, a C++ compiler and the [required packages](code/README.md#quick-start) installed, run these commands from the repository root.

~~~sh
cd code
Rscript --vanilla examples/quickstart.R
~~~

| Example | Script to run from `code/` | Manuscript |
| --- | --- | --- |
| Variable selection for the two indices | `Rscript --vanilla examples/selection.R` | Section 3.6 |
| Directional search after selection among starting values | `Rscript --vanilla examples/search.R 603` and `Rscript --vanilla examples/search.R 671` | Section 5.6 |
| Fitted objective and classification error | `Rscript --vanilla examples/figure.R search.png` | Appendix K.16 |

The search example compares a single start with three competing starts, each with and without active directional search. The [figure](code/reference/search.png) shows the same two samples after a change of coordinates. Both searches improved the fitted objective. Classification error fell in one sample and rose in the other. We selected these samples to illustrate the distinction. Section 5.6 reports averages across the full experiment.

Version 0.1.0 reproduces selected numerical results using synthetic data. See the [interface guide](code/docs/guide.md) for input formats and the assumptions behind the intervals.

Patient records are not distributed with the manuscript.
