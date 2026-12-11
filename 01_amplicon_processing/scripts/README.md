# 16S / 18S rRNA gene amplicon processing

Scripts used to process the 16S V6-V8 (B969F/BA1406R) and 18S V4 (E572F/E1009R)
MiSeq 2x300 reads, from raw reads to the filtered ASV tables. Steps 2-6 take the
marker (`16S` or `18S`) as the first argument. `run_amplicon_pipeline.sh` shows
the order in which they were run.

| Step | Script | What it does |
|---|---|---|
| 1 | `01_qiime2_quality.sh` | Read-quality visualisation (QIIME2 2022.2), before and after primer removal |
| 2 | `02_cutadapt.sh` | Primer removal (cutadapt) |
| 3 | `03_dada2.R` | Filtering, denoising, merging, chimera removal (DADA2 1.26.0, R 4.2.2) |
| 4 | `04_taxonomy.R` | Taxonomy: SILVA NR99 v138.1 (16S), PR2 v5.0.1 (18S), `minBoot = 80`; species by exact matching (`addSpecies`, 16S) |
| 5 | `05_filter_asv_tables.R` | Removal of organelle / host-derived ASVs, low-abundance ASVs and low-depth samples; optional manual BLAST refinement; taxonomy labelled "rank-NA" |
| 6 | `06_sample_summary.R` | Samples per site sequenced, retained and excluded |

## Parameters

| | 16S | 18S |
|---|---|---|
| `truncLen` | 270, 210 | 250, 210 |
| `truncQ`, `maxN`, `maxEE` | 2, 0, c(2, 2) | 2, 0, c(2, 2) |
| ASVs removed if | assigned to chloroplast (Order) or mitochondria (Family) | assigned to metazoans, plants and seaweeds |
| Minimum total sequences per ASV | 10 |
| Minimum total sequences per sample | 400 | not applied
| Minimum ASVs per sample | not applied | 5 |

## Outputs

`out_<marker>/results/` contains the ASV table (`ASV_table_nochim.tsv`), ASV
fasta, read-tracking table (`track.tsv`), taxonomy tables, the filtered tables
(`ASV_table_filtered_<marker>.tsv`, `taxonomy_filtered_<marker>.tsv`,
`taxonomy_filtered_labeled_<marker>.tsv`), `filter_summary_<marker>.tsv` (ASVs,
reads and samples after each step) and the sample summaries. Each script saves
its `sessionInfo()`.

## Note on the filtering step

The filters applied after taxonomic assignment were performed manually in
Microsoft Excel, on the ASV and taxonomy tables produced by `03_dada2.R` and
`04_taxonomy.R`: removal of ASVs assigned to chloroplasts and mitochondria (16S)
and to metazoans, plants and seaweeds (18S), removal of ASVs with few sequences,
and removal of samples with few sequences or ASVs. The manual refinement of
taxonomic assignments with BLAST was also done outside R.

`05_filter_asv_tables.R` implements the same criteria described in the Methods so
that the step can be reproduced and audited (scripts IA generate). The tables used in the manuscript
are the ones obtained in Excel.
