# TCC---Topologia-Gradiente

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
