# Gradient Topology

Supplement of the monograph: Bilbau et al., in prep.

This monograph is part of the undergraduate thesis of HS Bilbau, enrolled in the Institute of Mathematics, Statistics and Computer Science, University of São Paulo (IME - USP), Brazil.

[Ecological Synthesis Lab](https://marcomellolab.wordpress.com) (Sinteco).

Authors: Henrique S. Bilbau & [Marco A. R. Mello](https://orcid.org/0000-0002-9098-9427).

E-mail: [henriquesb\@usp.br](mailto:henriquesb@usp.br){.email}.

## Disclaimer

### Purpose

This repository contains processed data, code, and additional information used in the analyses presented in the aforementioned monograph. It is intended to provide transparency, reproducibility, and an educational resource for researchers interested in the methodologies described.

### Accuracy of contents

While every effort has been made to ensure that the materials provided are accurate and consistent with the findings reported in the paper, the authors do not guarantee the completeness or correctness of the repository contents. Users are encouraged to validate results independently.

### Usage and modifications

The contents are shared under the specified license. Users are free to use, modify, and distribute the code, data, and information in accordance with this license. The authors bear no responsibility for outcomes arising from the use or misuse of these materials.

### Support and maintenance

This repository is provided "as is," without any commitment to ongoing maintenance or support. Questions or issues may be addressed through the GitHub Issues tab or a designated contact e-mail, but responses are not guaranteed.

### Third-party dependencies

The repository may rely on third-party software or libraries. Users are responsible for ensuring compatibility and proper installation of these dependencies. The authors do not endorse or provide guarantees for any third-party software.

### Ethical use

Users are expected to comply with all applicable ethical and legal standards when using this repository, especially regarding the handling of sensitive or proprietary data.

### Citation

If you use this repository in your work (software, paper, book, chapter, monograph, dissertation, thesis, report, poster, talk, keynote, lecture or similar), please cite the original paper and the DOI to this repository. By using this repository, you acknowledge and accept the terms of this disclaimer.

## Functionality

The data and scripts provided here aim at making our study reproducible. You will find code to reproduce both the analyses and the figures, as well as the main supplementary material.

## List of folders and files

### **Data (folder)**

1.  bezerra.csv -\> data frame of the network that represents Malpighiaceae oil-flowers and associated oil-collecting bees from a Brazilian steppe ("caatinga").
2.  fonseca.csv -\> data frame of the network that represents ant-myrmecophyte associations in a Central Amazon tropical rainforest.
3.  queiroz.csv -\> data frame of the network that represents interactions of nocturnal flower visitation (assumed to result in pollination) between bats, hawkmoths, and plants in a brazilian caatinga (xeric environment).

### **Figures (folder)**

1.  Compound (folder)
2.  Gradient (folder)
3.  Nested (folder)

### **Results (folder)**

Folder where the Rdata stages are saved

1.  Data (folder)

### **gradient (.Rproj file)**
### **protocol (.R file)**
### **protocol (.Rmd file)**

## Instructions

1.  Choose the analysis you want to reproduce and go to the respective folder;

2.  Open the main script;

3.  Follow the instructions provided in the script.

Abra `gradient.Rproj` no RStudio. O projeto separa a execução das análises da
produção do relatório:

- `protocol.R` executa as análises e salva os objetos em `Results/` e as figuras
  em `Figures/`.
- `protocol.Rmd` lê esses arquivos e monta o relatório, sem executar o script,
  gerar permutações, ajustar modelos ou sobrescrever os resultados.

Depois de executar `protocol.R`, renderize o relatório pelo botão **Knit** no
RStudio ou, na raiz do projeto, com:

```r
rmarkdown::render("protocol.Rmd")
```

A renderização requer `rmarkdown`, `knitr` e Pandoc, que acompanha o RStudio.
O notebook não instala pacotes. O HTML resultante será `protocol.html`.
Com `Results/` e `Figures/` já preenchidas, não é necessário executar as análises
novamente para atualizar o texto ou renderizar o relatório.

Os seis arquivos `.RData` e as cinco figuras exportadas pelo script são
obrigatórios. O notebook lê cada etapa em um ambiente separado e conserva apenas
os objetos utilizados no relatório, evitando misturar objetos homônimos ou
restaurar o estado aleatório da análise na sessão de renderização.

As explicações originais do RMD foram preservadas para revisão manual. Algumas
seções descrevem gráficos que o script atual não exporta e a abordagem
"Cut the Tail", que não possui resultados salvos separados. Nesses locais, o
relatório informa a ausência dos arquivos ou resultados. Valores `NA` nos
resultados salvos são apresentados sem recalcular as estatísticas.
