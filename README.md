# Analysis of the *Macrocystis pyrifera* holobiont microbiome (16S/18S rRNA genes and metagenomes)

This repository contains the scripts and data tables that reproduce the amplicon, stadistic and metagenomic analyzes, and most of figures and tables of:

> Parada-Pozo G.\*, Rodríguez-Valdecantos G.\*, Moreno-Pino M., Guajardo E., Faugeron S.,
> Camus C., Trefault N. *Bacterial and microbial eukaryotic communities of the giant kelp
> Macrocystis pyrifera are origin site-structured with conserved functions.* mSystems
> (under review, manuscript mSystems00867-26). \*Equal contribution.


| Folder | Content |
|---|---|
| `01_amplicon_processing/` | From raw 16S and 18S reads to filtered ASV tables (QIIME2, cutadapt, DADA2, taxonomy, filtering) |
| `02_amplicon_statistics/` | Diversity, community composition, differential abundance and RDA of the amplicon data |
| `03_metagenomics/` | Metagenome processing, functional annotation and functional analyses |

**Data availability**

The raw amplicon data are available in the NCBI SRA under BioProject 16S rRNA: PRJNA1169779; 18S rRNA: PRJNA1197223, and raw metagenomes are available in the NCBI SRA under BioProject PRJNA1210579. 

** Citation **

If you use these scripts or data, please cite the article above. For questions, contact the corresponding author,
Nicole Trefault (nicole.trefault@umayor.cl), Centro GEMA, Universidad Mayor, Chile.
