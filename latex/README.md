# A Personalized Joint Model with Two Genetic Indices for Tumor Response and Survival

**Wen Teng**<sup>1</sup>, **Laurent Briollais**<sup>1,2&#42;</sup>, and **Bingshu E. Chen**<sup>3</sup>

<sup>1</sup> Lunenfeld-Tanenbaum Research Institute, Sinai Health, Toronto, Ontario, Canada  
<sup>2</sup> Division of Biostatistics, Dalla Lana School of Public Health, University of Toronto, Toronto, Ontario, Canada  
<sup>3</sup> Department of Public Health Sciences and Canadian Cancer Trials Group, Queen’s University, Kingston, Ontario, Canada

<sup>&#42;</sup> **Corresponding author** &nbsp; Laurent Briollais · [laurent@lunenfeld.ca](mailto:laurent@lunenfeld.ca)

This source distribution builds the article with its references and supplementary material. The LaTeX entry point is PJM_Manuscript.tex.

## Build

From the directory containing this file, run the following command with a current TeX Live installation.

~~~sh
latexmk -pdf -interaction=nonstopmode -halt-on-error PJM_Manuscript.tex
~~~

Alternatively, run the following command three times, or until the cross-references have stabilized.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error PJM_Manuscript.tex
~~~

The output is PJM_Manuscript.pdf. The bibliography and figures are included. Compilation requires no patient records, analysis software or network access.

## Organization

- PJM_Manuscript.tex contains the preamble, abstract, introduction, discussion and assembly order.
- The sections directory contains the model, estimation, directional search, inference, simulations and COMPASS analysis.
- The appendices directory contains a linked guide, supporting calculations, proofs, a numerical example and additional COMPASS and simulation results.
- The figures directory contains six vector illustrations.
- The file references.tex contains the bibliography.

## Simulation results

Figure 2 and Section 5.4 use 200 paired samples in each of the OP and OC screening comparisons. Table 2A also reports the comparisons with disjoint marker sets. Appendix K.6 examines sample size at screening. K.17 examines tuning conditional on the selected supports and K.18 examines selection of a single survival marker. The accompanying electronic tables are optional for compilation.

The source is for typesetting. The figures include individual simulated examples. The archive contains no patient-level data, fitted model objects or replicate-level data files.
