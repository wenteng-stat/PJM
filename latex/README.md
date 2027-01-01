# A Personalized Joint Model with Two Genetic Indices for Tumor Response and Survival

**Wen Teng**<sup>1</sup>, **Laurent Briollais**<sup>1,2&#42;</sup>, and **Bingshu E. Chen**<sup>3</sup>

<sup>1</sup> Lunenfeld-Tanenbaum Research Institute, Sinai Health, Toronto, Ontario, Canada<br>
<sup>2</sup> Division of Biostatistics, Dalla Lana School of Public Health, University of Toronto, Toronto, Ontario, Canada<br>
<sup>3</sup> Department of Public Health Sciences and Canadian Cancer Trials Group, Queen’s University, Kingston, Ontario, Canada

<sup>&#42;</sup> **Corresponding author** &nbsp; Laurent Briollais · [laurent@lunenfeld.ca](mailto:laurent@lunenfeld.ca)

[Manuscript and supplementary material](../PJM.pdf)

## LaTeX source

Compile [PJM_Integrated.tex](PJM_Integrated.tex) to produce the complete paper. This file contains the preamble and specifies the order of the article and appendices.

- [PJM_Master_Revised.tex](PJM_Master_Revised.tex) contains the title, authors, abstract, Sections 1–7 and the shared bibliography.
- [appendices/](appendices/) contains the supplementary material. The [guide](appendices/contents.tex) links to Appendices A–K.
- [figures/](figures/) contains the four figures in the article and the two supplementary figures.

## Compilation

From this directory, run the following command with a standard TeX Live installation.

~~~sh
latexmk -pdf -interaction=nonstopmode -halt-on-error PJM_Integrated.tex
~~~

Alternatively, run the following command three times or until the cross-references stabilize.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error PJM_Integrated.tex
~~~

The output is `PJM_Integrated.pdf`. The repository provides the compiled paper as [PJM.pdf](../PJM.pdf). All references and figures are included. Compilation requires no patient records or analysis software.

## Supplementary material

The entry files below are in [appendices/](appendices/). Several of them load additional files from the same directory.

| Part | Subject | Entry files |
| --- | --- | --- |
| Guide | Linked contents | contents.tex |
| A | Model and estimation | estimation.tex |
| B | Projection and GEM monotonicity | projection.tex |
| C | Information and fixed-score inference | information.tex |
| D | Joint strong consistency | consistency.tex |
| E | Treatment contrasts and subgroup boundaries | structure.tex, identification.tex, boundary.tex |
| F | Survival, restricted means and time weights | survival.tex, time_weights.tex |
| G | Inference at original patient profiles | profile_inference.tex, auxiliary_information.tex, list_comparison.tex |
| H | Directional search | search.tex |
| I | COMPASS | compass.tex |
| J | Fixed-dimensional inference | fixed_inference.tex |
| K | Simulations and additional results | simulation_details.tex |
