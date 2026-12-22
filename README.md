# Resilience after vaccination identifies a consistent signal of negative frequency-dependent selection across populations of *Streptococcus pneumoniae*

Code corresponding to the paper: Resilience after vaccination identifies a consistent signal of negative frequency-dependent selection across populations of *Streptococcus pneumoniae* (2026)

Pamela P. Martinez*, Samantha G. Palace*, Indra González Ojeda*, Xueting Qiu, Taj Azarian, Laura L. Hammitt, William P. Hanage, Marc Lipsitch

[Let's add the bioRxiv and/or journal DOI when we have it]

This repository contains the code, input data and output files used to identify accessory loci (clusters of orthologous groups, COGs) whose post-vaccine frequencies are consistent with negative frequency-dependent selection (NFDS) in two pneumococcal carriage populations, the Southwest US and Massachusetts. COGs are ranked by three measures of ecological resilience, and the top-ranked COGs are used in a quadratic programming (QP) model to predict post-vaccine strain (GPSC) frequencies, both within and across populations.

## Genomes and pangenome

The pangenome analysis used 9,029 genomes: carriage isolates from several datasets and 122 complete *S. pneumoniae* reference genomes from NCBI. These are the same genomes and pangenome described in the CLARC paper (González Ojeda et al., 2025). Accession numbers, assemblies (.fasta), annotations (.gff) and the raw Roary and CLARC outputs can be found in the Zenodo folder of that paper: https://doi.org/10.5281/zenodo.15156896 and its GitHub repository: https://github.com/IndraGonz/2024_GonzalezOjeda_CLARC

This study uses the Southwest US (930 genomes, 1998-2012) and Massachusetts (1,344 genomes, 2001-2014) datasets. Each isolate's accession number is listed in the first columns of the presence/absence matrix described below.

## Accessory gene presence/absence matrix

The matrix contains the 1,603 accessory COGs that were present at 5-95% frequency in each of the three largest carriage datasets (Massachusetts, Southwest US and Maela). COGs were defined with Roary and refined with CLARC v1.2.5.

data: [`data/acc_pres_abs_MMN_1603.csv`](data/acc_pres_abs_MMN_1603.csv). One row per isolate. The first five columns are metadata (`Dataset`, `Accession`, `serotype`, `year`, `GPSC`). The remaining 1,603 columns are COGs (1 = present, 0 = absent). In the `Dataset` column, the Southwest US is labelled `Navajo` and Massachusetts is labelled `MA`. Maela isolates are included only because they were used to define the COG set and are not analyzed further.

Representative sequences for each of the 1,603 accessory COGs can be found at [acc_gene_seqs_1603.fasta](data/acc_gene_seqs_1603.fasta). These were used as the input to EggNOG mapper to functionally annotate.

## Overview of the analysis

Epochs are defined by sampling year. Southwest US: E1 1998-2001, E2 2006-2008, E3 2010-2012. Massachusetts: E1 2001, E2 2007-2009, E3 2011. Isolates are classified as vaccine type (VT) when their serotype is in PCV7 (4, 6A, 6B, 6E, 9V, 14, 18C, 19F, 23F). COGs with a pre-vaccine (E1) frequency between 5% and 95% that are neither absent from nor fixed in E1 non-vaccine-type isolates in both populations are analyzed, leaving 1,412 COGs.

All R analyses are in a single R Markdown file, [`code/NFDS_resilience_Dec2026.Rmd`](code/NFDS_resilience_Dec2026.Rmd). It requires the R packages `tidyverse`, `quadprog` and `cowplot`. The sections referred to below are the numbered headings in that file.

## Conceptual diagram of the resilience estimates (Figure 1)

Three resilience estimates are calculated for each COG in each population, named `r2_3` (R<sub>2→3</sub>), `ri_2` (R<sub>i→2</sub>) and `ri_3` (R<sub>i→3</sub>) in the output files.

![Figure 1](figures/Fig1_ConceptualResilience.png)

figure: [`figures/Fig1_ConceptualResilience.png`](figures/Fig1_ConceptualResilience.png). This is a conceptual diagram and has no associated code.

## Within-population prediction of post-vaccine strain frequencies (Figure 2)

COGs are ranked by each resilience estimate, and the top *n* COGs are used in the QP model (solve.QP from the quadprog R package) to predict E3 GPSC frequencies from E1 COG frequencies. The prediction error (sum of squared errors, SSE) is compared with 1,000 random COG subsets of the same size. Panels A-E are the Southwest US and panels F-J are Massachusetts.

![Figure 2](figures/Fig2_WithinPop.png)

code: Rmd section "4. Prediction within Southwest US" (Figure 2A-E) and section "5. Prediction within Mass" (Figure 2F-J).

data: The COGs in the best-performing subset for each population and ranking are in [`results/within_population/`](results/within_population/), named `{SW|MA}_{r2_3|ri_2|ri_3}_best_solution.csv`.

## Cross-population prediction of post-vaccine strain frequencies (Figure 3)

Rankings and E1 COG frequencies from one population are used to predict E3 strain frequencies in the other, in both directions. The COGs shared by the best Southwest US R<sub>i→2</sub> and Massachusetts R<sub>i→3</sub> subsets are tested against 10,000 random pairs of subsets.

![Figure 3](figures/Fig3_CrossPopE3.png)

code: Rmd section "7. Cross-population predictions E3". The permutation test for the shared COGs is in section "7.5 Permutation: shared COGs".

data: The best-performing subsets are in [`results/cross_population_E3/`](results/cross_population_E3/), named `SWtoMAE3_*` (Southwest US predicting Massachusetts) and `MAtoSWE3_*` (Massachusetts predicting Southwest US). [`Cross_pop_shared_best_COGs.csv`](results/cross_population_E3/Cross_pop_shared_best_COGs.csv) lists the 233 shared COGs.

## Supplementary figures

**Figure S1. Strain and COG frequencies at E1 in the two populations.**

![Figure S1](figures/FigS1_GPSCs_COGs.png)

code: Rmd sections "2. COG frequencies" and "3. GPSCs".

**Figure S2. Linkage disequilibrium between populations.** Pairwise linkage disequilibrium (r²) between all pairs of the 1,412 analyzed COGs was calculated at E1 in each population and compared with Spearman and Pearson correlations. A permutation null (100 permutations) shuffles the pairing of gene pairs between populations.

![Figure S2](figures/FigS2_LD_crosspop.png)

code: [`code/SuppFigS2_LD_analysis.ipynb`](code/SuppFigS2_LD_analysis.ipynb). It requires Python with `pandas`, `numpy`, `matplotlib` and `scipy`.

data: Input is `data/acc_pres_abs_MMN_1603.csv`. The notebook saves the figure and a summary table of the statistics.

**Figure S3. Distribution of resilience values.**

![Figure S3](figures/FigS3_resilience_sw_ma.png)

code: Rmd section "5.5 Plots" (subsection "SI plot residuals").

**Figure S4. Cross-population prediction of pre-vaccine (E1) strain frequencies.**

![Figure S4](figures/FigS4_CrossPopE1.png)

code: Rmd section "6. Cross-population predictions E1".

data: The best-performing subsets are in [`results/cross_population_E1/`](results/cross_population_E1/), named `SWtoMAE1_*` and `MAtoSWE1_*`.

## Supplementary tables

Tables S1-S4 (sample sizes per epoch, within- and cross-population prediction summaries, and the overlap test) are reported in the Supplementary Information. They are calculated in Rmd section "8. Tables".

**Table S5. Functional annotation of the shared COGs.** The representative sequences of the accessory COGs were annotated against the eggNOG database v5.0 using eggNOG-mapper with default parameters. The notebook annotates the 233 shared COGs with their gene name, COG functional category and eggNOG description. COGs with no eggNOG annotation are marked NA.

code: [`code/TableS5_annotation.ipynb`](code/TableS5_annotation.ipynb). It requires Python with `pandas` and `openpyxl`.

data: eggNOG output for all 1,603 accessory COGs is in [`data/eggnog_annotations_acc_1603.xlsx`](data/eggnog_annotations_acc_1603.xlsx). The resulting table is [`tables/TableS5_shared_best_COGs.xlsx`](tables/TableS5_shared_best_COGs.xlsx).
