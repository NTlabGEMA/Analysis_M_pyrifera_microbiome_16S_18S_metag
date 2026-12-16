# 02_amplicon_statistics

Statistical analyses of the 16S (bacteria) and 18S (microeukaryotes) amplicon datasets from the *Macrocystis pyrifera* microbiome study.

## Overview

Analyses were run in R on ASV tables at the ASV or genus level, depending on the step. Hosts were compared by morphotype (*integrifolia* vs. *pyrifera*), genetic cluster (North, Center, South) and sampling site.

## Analyses

1. **Alpha diversity**: Shannon index at ASV level. Seven GLMs/GLMMs (genotype, morphotype, site) compared with AICc. When model assumptions failed (Shapiro–Wilk, Bartlett, Levene), Kruskal–Wallis with Dunn post-hoc (Bonferroni) was used.
2. **Beta diversity**: Hellinger transformation, Bray-Curtis distances, outlier screening (mean + 1.5×SD) and NMDS (`microeco`).
3. **SIMPER**: ASVs, genera and classes driving between-group differences (`vegan`).
4. **PERMANOVA (M1–M6)**: Effects of morphotype, genotype, site and nested site-within-genotype, including stratified permutations. Pairwise post-hoc tests with BH correction. Homogeneity of dispersions checked with PERMDISP (`betadisper`).
5. **Unique/shared ASVs**: Presence–absence analysis by site, genotype and morphotype (`UpSetR`).
6. **Differential abundance (genus level)**: ALDEx2 and ANCOM-BC2. Only genera significant in both are kept (eukaryotes: ANCOM-BC2 only, since ALDEx2 found none). FDR < 0.05.
7. **Environmental drivers (RDA)**: Bio-ORACLE 3.0 climatologies and Copernicus Marine data (SST, nitrate, silicate, KD490). RDA on Hellinger-transformed genus data (`vegan`), with SIMPER-based pre-selection for bacteria.

## Main R packages

`phyloseq`, `vegan`, `microeco`, `UpSetR`, `ALDEx2`, `ANCOMBC`, `ggplot2`, `sf`, `CopernicusMarine`

## Notes

- Statistical details are described in the Methods section of the manuscript.
- Raw sequences: NCBI BioProject PRJNA1210579.
