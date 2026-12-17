# Gradient Topology

Supplement of the monograph: Bilbau et al.

This monograph is part of the undergraduate thesis of Henrique S. Bilbau, enrolled in the Institute of Mathematics, Statistics and Computer Science, University of São Paulo (IME - USP), Brazil.

[Ecological Synthesis Lab](https://marcomellolab.wordpress.com) (Sinteco).

Authors: Henrique S. Bilbau & [Marco A. R. Mello](https://orcid.org/0000-0002-9098-9427).

E-mail: [henriquesb@usp.br](mailto:henriquesb@usp.br){.email}.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25334179.svg)](https://doi.org/10.5281/zenodo.25334179)

## Disclaimer

### Purpose

This repository contains processed data, code, and additional information used in the analyses presented in the aforementioned monograph. It is intended to provide transparency, reproducibility, and an educational resource for researchers interested in the methodologies described.

### Accuracy of contents

While every effort has been made to ensure that the materials provided are accurate and consistent with the findings reported in the monograph, the authors do not guarantee the completeness or correctness of the repository contents. Users are encouraged to validate results independently.

### Usage and modifications

The contents are shared under the specified license. Users are free to use, modify, and distribute the code, data, and information in accordance with this license. The authors bear no responsibility for outcomes arising from the use or misuse of these materials.

### Support and maintenance

This repository is provided "as is," without any commitment to ongoing maintenance or support. Questions or issues may be addressed through the GitHub Issues tab or a designated contact e-mail, but responses are not guaranteed.

### Third-party dependencies

The repository may rely on third-party software or libraries. Users are responsible for ensuring compatibility and proper installation of these dependencies. The authors do not endorse or provide guarantees for any third-party software.

### Ethical use

Users are expected to comply with all applicable ethical and legal standards when using this repository, especially regarding the handling of sensitive or proprietary data.

### Citation

If you use this repository in your work (software, paper, book, chapter, monograph, dissertation, thesis, report, poster, talk, keynote, lecture or similar), please cite the original monograph and the DOI of this repository. By using this repository, you acknowledge and accept the terms of this disclaimer.

## Functionality

The data and scripts provided here aim at making our study reproducible. You will find code to reproduce both the analyses and the figures, as well as the main supplementary material.

## List of folders and files

### **Data (folder)**

1.  `bezerra.csv` -\> data frame of the network that represents Malpighiaceae oil-flowers and associated oil-collecting bees from Brazilian Caatinga.
2.  `fonseca.csv` -\> data frame of the network that represents ant-myrmecophyte associations in a Central Amazon tropical rainforest.
3. `queiroz.csv` -\> data frame of the network that represents interactions of nocturnal flower visitation (assumed to result in pollination) between bats, hawkmoths, and plants in a brazilian caatinga (xeric environment).

### **Figures (folder) - created after code execution**

1. `Compound` (folder)  -\> Where the figures generated for the compound network are saved.
2.  `Gradient` (folder)  -\> Where the figures generated for the gradient network are saved.
3.  `Nested` (folder)  -\> Where the figures generated for the nested network are saved.

### **Results (folder) - created after code execution**

Folder where `.RData` stage files are saved.

### **gradient (.Rproj file)**

Defines the RStudio project working directory.

### **protocol (.R file)**

Contains the code for the analyses in this protocol, computing C-score, CDD, and Scree Slope values for each network along with their corresponding null model comparisons.

### **protocol (.Rmd file)**

Reads the `.RData` stage files and compiles the results into an HTML report (`protocol.html`).

## Instructions
Open `gradient.Rproj` in RStudio. The project separates the execution of the analyses from the generation of the report.

- `protocol.R` executes the analyses and saves the objects in `Results/` and the figures in `Figures/`.
- `protocol.Rmd` reads these files and compiles the results into a report without re-running the analysis script.

After running `protocol.R`, compile the report using the **Knit** button in RStudio or, from the project root, with:

```r
rmarkdown::render("protocol.Rmd")
```

Rendering requires `rmarkdown`, `knitr` and Pandoc (which comes bundled with RStudio). The R Markdown document does not install packages automatically, and the resulting HTML file will be `protocol.html`. Once `Results/` and `Figures/` are already populated, you do not need to re-run the analyses just to update text or re-render the report.
