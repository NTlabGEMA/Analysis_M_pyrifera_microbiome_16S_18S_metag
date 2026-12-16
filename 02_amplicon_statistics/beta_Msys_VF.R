# =============================================================================
# beta_Msys_VF.R
# Beta diversity of bacteria (16S) and microbial eukaryotes (18S)
# associated with Macrocystis pyrifera
#
# Manuscript: Parada-Pozo, Rodríguez-Valdecantos et al. (mSystems), VF
# Outputs: Table 1 (PERMANOVA M1-M6 and PERMDISP) and NMDS figure (one
#          ordination per data set)
#
# Input data (data/raw/):
#   16S: Samp_ASV_Ab_16S.csv, Samp_metadata_16S.csv, Samp_tax_16S.csv
#   18S: Samp_ASV_Ab_18S.csv, Samp_metadata_18S.csv, Samp_tax_18S.csv
#
# Outputs: results/beta_Msys_VF/
# =============================================================================


# -----------------------------------------------------------------------------
# 1. PACKAGES AND PARAMETERS
# -----------------------------------------------------------------------------

library(here)
library(vegan)       # Hellinger, Bray-Curtis, PERMANOVA (adonis2), PERMDISP (betadisper)
library(permute)     # stratified permutations
library(microeco)    # NMDS
library(ggplot2)
library(patchwork)

set.seed(42)
n_perm_permanova <- 9999
n_perm_permdisp  <- 999

dir_out <- here("results", "beta_Msys_VF")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

order_genotype   <- c("North", "Center", "South")
order_morphotype <- c("Integrifolia", "Pyrifera")
order_site       <- c("Las Docas (N)", "Algarrobo (N)", "Navidad (C)", "Topocalma (C)",
                      "Pargua (C)", "Los Chonos (C)", "Ilque (S)", "San Antonio (S)")

col_site <- c("Las Docas (N)" = "#F2b6b6", "Algarrobo (N)" = "#bd6464",
              "Navidad (C)" = "#d4c84d",   "Topocalma (C)" = "#f5f0b0",
              "Pargua (C)" = "#8a9e3b",    "Los Chonos (C)" = "#5e7029",
              "Ilque (S)" = "#2c5977",     "San Antonio (S)" = "#a8bfcc")


# -----------------------------------------------------------------------------
# 2. DATA
# -----------------------------------------------------------------------------

# --- Bacteria (16S) ---
asv_16S  <- read.csv(here("data", "raw", "16S", "Samp_ASV_Ab_16S.csv"), sep = ";",
                     row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM")
tax_16S  <- read.csv(here("data", "raw", "16S", "Samp_tax_16S.csv"), sep = ";",
                     row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM")
meta_16S <- read.csv(here("data", "raw", "16S", "Samp_metadata_16S.csv"), sep = ";",
                     check.names = FALSE, fileEncoding = "UTF-8-BOM")
meta_16S <- meta_16S[match(colnames(asv_16S), meta_16S$Sample), ]
rownames(meta_16S) <- meta_16S$Sample
stopifnot(identical(meta_16S$Sample, colnames(asv_16S)))

# --- Microbial eukaryotes (18S) ---
asv_18S  <- read.csv(here("data", "raw", "18S", "Samp_ASV_Ab_18S.csv"), sep = ";",
                     row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM")
tax_18S  <- read.csv(here("data", "raw", "18S", "Samp_tax_18S.csv"), sep = ";",
                     row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM")
meta_18S <- read.csv(here("data", "raw", "18S", "Samp_metadata_18S.csv"), sep = ";",
                     check.names = FALSE, fileEncoding = "UTF-8-BOM")
meta_18S <- meta_18S[match(colnames(asv_18S), meta_18S$Sample), ]
rownames(meta_18S) <- meta_18S$Sample
stopifnot(identical(meta_18S$Sample, colnames(asv_18S)))


# -----------------------------------------------------------------------------
# 3. RELATIVE ABUNDANCE -> HELLINGER -> BRAY-CURTIS
# -----------------------------------------------------------------------------
# Samples in rows. Relative abundance = reads of each ASV / total reads of the
# sample; Hellinger = square root of the relative abundances.

rel_16S  <- t(asv_16S) / colSums(asv_16S)
hel_16S  <- decostand(rel_16S, method = "hellinger")
bc_16S   <- vegdist(hel_16S, method = "bray")

rel_18S  <- t(asv_18S) / colSums(asv_18S)
hel_18S  <- decostand(rel_18S, method = "hellinger")
bc_18S   <- vegdist(hel_18S, method = "bray")


# -----------------------------------------------------------------------------
# 4. OUTLIERS: mean BC dissimilarity > mean + 1.5 x SD
# -----------------------------------------------------------------------------

# --- Bacteria ---
bc_mat_16S  <- as.matrix(bc_16S)
mean_bc_16S <- rowSums(bc_mat_16S) / (nrow(bc_mat_16S) - 1)   # mean BC to all other samples
thr_16S     <- mean(mean_bc_16S) + 1.5 * sd(mean_bc_16S)
outliers_16S <- names(mean_bc_16S)[mean_bc_16S > thr_16S]
thr_16S
outliers_16S

# --- Microbial eukaryotes ---
bc_mat_18S  <- as.matrix(bc_18S)
mean_bc_18S <- rowSums(bc_mat_18S) / (nrow(bc_mat_18S) - 1)
thr_18S     <- mean(mean_bc_18S) + 1.5 * sd(mean_bc_18S)
outliers_18S <- names(mean_bc_18S)[mean_bc_18S > thr_18S]
thr_18S
outliers_18S

outliers <- data.frame(
  Domain    = c(rep("Bacteria", length(outliers_16S)), rep("Eukarya", length(outliers_18S))),
  Sample    = c(outliers_16S, outliers_18S),
  Mean_BC   = round(c(mean_bc_16S[outliers_16S], mean_bc_18S[outliers_18S]), 4),
  Threshold = round(c(rep(thr_16S, length(outliers_16S)), rep(thr_18S, length(outliers_18S))), 4))
outliers
write.csv(outliers, file.path(dir_out, "Outliers.csv"), row.names = FALSE)

# --- Data without outliers (used in all following sections) ---
keep_16S <- setdiff(rownames(hel_16S), outliers_16S)
hel_16S  <- hel_16S[keep_16S, colSums(hel_16S[keep_16S, ]) > 0]
bc_16S   <- vegdist(hel_16S, method = "bray")
meta_16S <- meta_16S[keep_16S, ]

keep_18S <- setdiff(rownames(hel_18S), outliers_18S)
hel_18S  <- hel_18S[keep_18S, colSums(hel_18S[keep_18S, ]) > 0]
bc_18S   <- vegdist(hel_18S, method = "bray")
meta_18S <- meta_18S[keep_18S, ]

meta_16S$Site       <- factor(meta_16S$Site,       levels = intersect(order_site, meta_16S$Site))
meta_16S$Genotype   <- factor(meta_16S$Genotype,   levels = order_genotype)
meta_16S$Morphotype <- factor(meta_16S$Morphotype, levels = order_morphotype)
meta_18S$Site       <- factor(meta_18S$Site,       levels = intersect(order_site, meta_18S$Site))
meta_18S$Genotype   <- factor(meta_18S$Genotype,   levels = order_genotype)
meta_18S$Morphotype <- factor(meta_18S$Morphotype, levels = order_morphotype)

c(Bacteria = nrow(hel_16S), Eukarya = nrow(hel_18S))   # samples for beta diversity


# -----------------------------------------------------------------------------
# 5. NMDS (microeco)
# -----------------------------------------------------------------------------
# microeco computes Bray-Curtis on the Hellinger-transformed table and runs
# the NMDS (vegan::metaMDS, 2 dimensions).

# --- Bacteria ---
mt_16S <- microtable$new(otu_table    = as.data.frame(t(hel_16S)),
                         tax_table    = tax_16S[colnames(hel_16S), ],
                         sample_table = meta_16S)
mt_16S$cal_betadiv(method = "bray")
set.seed(42)
nmds_16S <- trans_beta$new(dataset = mt_16S, measure = "bray", group = "Site")
nmds_16S$cal_ordination(method = "NMDS")
stress_16S <- nmds_16S$res_ordination$model$stress
stress_16S

# --- Microbial eukaryotes ---
mt_18S <- microtable$new(otu_table    = as.data.frame(t(hel_18S)),
                         tax_table    = tax_18S[colnames(hel_18S), ],
                         sample_table = meta_18S)
mt_18S$cal_betadiv(method = "bray")
set.seed(42)
nmds_18S <- trans_beta$new(dataset = mt_18S, measure = "bray", group = "Site")
nmds_18S$cal_ordination(method = "NMDS")
stress_18S <- nmds_18S$res_ordination$model$stress
stress_18S

# --- Figure ---
nmds_plot_16S <- nmds_16S$plot_ordination(plot_color = "Site", plot_shape = "Genotype",
                                          color_values = col_site[levels(meta_16S$Site)]) +
  labs(title = "A. Bacteria") +
  theme_classic()
nmds_plot_18S <- nmds_18S$plot_ordination(plot_color = "Site", plot_shape = "Genotype",
                                          color_values = col_site[levels(meta_18S$Site)]) +
  labs(title = "B. Microbial eukaryotes") +
  theme_classic()

fig_nmds <- nmds_plot_16S + nmds_plot_18S
fig_nmds
ggsave(file.path(dir_out, "Fig_NMDS.svg"), fig_nmds, width = 13, height = 5.5)


# -----------------------------------------------------------------------------
# 6. PERMANOVA MODELS M1-M6 (Table 1)
# -----------------------------------------------------------------------------
#   M1  ~ Morphotype
#   M2  ~ Genotype
#   M3  ~ Site
#   M4  ~ Genotype + Site within Genotype (nested)
#   M5  ~ Genotype, permutations stratified by Site
#   M6  ~ Site,     permutations stratified by Genotype

# --- 6.1 Bacteria ---
set.seed(42); M1_16S <- adonis2(bc_16S ~ Morphotype, data = meta_16S, permutations = n_perm_permanova)
set.seed(42); M2_16S <- adonis2(bc_16S ~ Genotype,   data = meta_16S, permutations = n_perm_permanova)
set.seed(42); M3_16S <- adonis2(bc_16S ~ Site,       data = meta_16S, permutations = n_perm_permanova)
set.seed(42); M4_16S <- adonis2(bc_16S ~ Genotype / Site, data = meta_16S, permutations = n_perm_permanova, by = "terms")
set.seed(42); M5_16S <- adonis2(bc_16S ~ Genotype, data = meta_16S,
                                permutations = how(blocks = meta_16S$Site, nperm = n_perm_permanova))
set.seed(42); M6_16S <- adonis2(bc_16S ~ Site, data = meta_16S,
                                permutations = how(blocks = meta_16S$Genotype, nperm = n_perm_permanova))
M1_16S; M2_16S; M3_16S; M4_16S; M5_16S; M6_16S

# --- 6.2 Microbial eukaryotes ---
set.seed(42); M1_18S <- adonis2(bc_18S ~ Morphotype, data = meta_18S, permutations = n_perm_permanova)
set.seed(42); M2_18S <- adonis2(bc_18S ~ Genotype,   data = meta_18S, permutations = n_perm_permanova)
set.seed(42); M3_18S <- adonis2(bc_18S ~ Site,       data = meta_18S, permutations = n_perm_permanova)
set.seed(42); M4_18S <- adonis2(bc_18S ~ Genotype / Site, data = meta_18S, permutations = n_perm_permanova, by = "terms")
set.seed(42); M5_18S <- adonis2(bc_18S ~ Genotype, data = meta_18S,
                                permutations = how(blocks = meta_18S$Site, nperm = n_perm_permanova))
set.seed(42); M6_18S <- adonis2(bc_18S ~ Site, data = meta_18S,
                                permutations = how(blocks = meta_18S$Genotype, nperm = n_perm_permanova))
M1_18S; M2_18S; M3_18S; M4_18S; M5_18S; M6_18S

# --- 6.3 PERMANOVA table ---
permanova <- data.frame(
  Model = c("M1", "M2", "M3", "M4", "M4", "M5", "M6"),
  Term  = c("Morphotype", "Genotype", "Site", "Genotype", "Site(Genotype)",
            "Genotype | strata = Site", "Site | strata = Genotype"),
  Bacteria_df = c(M1_16S$Df[1], M2_16S$Df[1], M3_16S$Df[1], M4_16S$Df[1], M4_16S$Df[2], M5_16S$Df[1], M6_16S$Df[1]),
  Bacteria_F  = round(c(M1_16S$F[1], M2_16S$F[1], M3_16S$F[1], M4_16S$F[1], M4_16S$F[2], M5_16S$F[1], M6_16S$F[1]), 4),
  Bacteria_R2 = round(c(M1_16S$R2[1], M2_16S$R2[1], M3_16S$R2[1], M4_16S$R2[1], M4_16S$R2[2], M5_16S$R2[1], M6_16S$R2[1]), 4),
  Bacteria_p  = c(M1_16S$`Pr(>F)`[1], M2_16S$`Pr(>F)`[1], M3_16S$`Pr(>F)`[1], M4_16S$`Pr(>F)`[1],
                  M4_16S$`Pr(>F)`[2], M5_16S$`Pr(>F)`[1], M6_16S$`Pr(>F)`[1]),
  Eukarya_df  = c(M1_18S$Df[1], M2_18S$Df[1], M3_18S$Df[1], M4_18S$Df[1], M4_18S$Df[2], M5_18S$Df[1], M6_18S$Df[1]),
  Eukarya_F   = round(c(M1_18S$F[1], M2_18S$F[1], M3_18S$F[1], M4_18S$F[1], M4_18S$F[2], M5_18S$F[1], M6_18S$F[1]), 4),
  Eukarya_R2  = round(c(M1_18S$R2[1], M2_18S$R2[1], M3_18S$R2[1], M4_18S$R2[1], M4_18S$R2[2], M5_18S$R2[1], M6_18S$R2[1]), 4),
  Eukarya_p   = c(M1_18S$`Pr(>F)`[1], M2_18S$`Pr(>F)`[1], M3_18S$`Pr(>F)`[1], M4_18S$`Pr(>F)`[1],
                  M4_18S$`Pr(>F)`[2], M5_18S$`Pr(>F)`[1], M6_18S$`Pr(>F)`[1]))
permanova
write.csv(permanova, file.path(dir_out, "Table1_PERMANOVA.csv"), row.names = FALSE)


# -----------------------------------------------------------------------------
# 7. POST-HOC PAIRWISE PERMANOVA (BH-FDR)
# -----------------------------------------------------------------------------
# All pairwise combinations of genotypes and of sites. Each pair: PERMANOVA on
# the samples of the two groups.

bc_mat_16S <- as.matrix(bc_16S)
bc_mat_18S <- as.matrix(bc_18S)

# --- 7.1 Bacteria, genotypes ---
pairs <- combn(levels(meta_16S$Genotype), 2)
pw_geno_16S <- data.frame(Domain = "Bacteria", Factor = "Genotype",
                          Pair = paste(pairs[1, ], "vs", pairs[2, ]), F = NA, R2 = NA, p = NA)
for (i in seq_len(ncol(pairs))) {
  s  <- meta_16S$Genotype %in% pairs[, i]
  set.seed(42)
  pw <- adonis2(as.dist(bc_mat_16S[s, s]) ~ Genotype, data = droplevels(meta_16S[s, ]),
                permutations = n_perm_permanova)
  pw_geno_16S[i, c("F", "R2", "p")] <- c(pw$F[1], pw$R2[1], pw$`Pr(>F)`[1])
}
pw_geno_16S$p_BH <- p.adjust(pw_geno_16S$p, method = "BH")

# --- 7.2 Bacteria, sites ---
pairs <- combn(levels(meta_16S$Site), 2)
pw_site_16S <- data.frame(Domain = "Bacteria", Factor = "Site",
                          Pair = paste(pairs[1, ], "vs", pairs[2, ]), F = NA, R2 = NA, p = NA)
for (i in seq_len(ncol(pairs))) {
  s  <- meta_16S$Site %in% pairs[, i]
  set.seed(42)
  pw <- adonis2(as.dist(bc_mat_16S[s, s]) ~ Site, data = droplevels(meta_16S[s, ]),
                permutations = n_perm_permanova)
  pw_site_16S[i, c("F", "R2", "p")] <- c(pw$F[1], pw$R2[1], pw$`Pr(>F)`[1])
}
pw_site_16S$p_BH <- p.adjust(pw_site_16S$p, method = "BH")

# --- 7.3 Eukaryotes, genotypes ---
pairs <- combn(levels(meta_18S$Genotype), 2)
pw_geno_18S <- data.frame(Domain = "Eukarya", Factor = "Genotype",
                          Pair = paste(pairs[1, ], "vs", pairs[2, ]), F = NA, R2 = NA, p = NA)
for (i in seq_len(ncol(pairs))) {
  s  <- meta_18S$Genotype %in% pairs[, i]
  set.seed(42)
  pw <- adonis2(as.dist(bc_mat_18S[s, s]) ~ Genotype, data = droplevels(meta_18S[s, ]),
                permutations = n_perm_permanova)
  pw_geno_18S[i, c("F", "R2", "p")] <- c(pw$F[1], pw$R2[1], pw$`Pr(>F)`[1])
}
pw_geno_18S$p_BH <- p.adjust(pw_geno_18S$p, method = "BH")

# --- 7.4 Eukaryotes, sites ---
pairs <- combn(levels(meta_18S$Site), 2)
pw_site_18S <- data.frame(Domain = "Eukarya", Factor = "Site",
                          Pair = paste(pairs[1, ], "vs", pairs[2, ]), F = NA, R2 = NA, p = NA)
for (i in seq_len(ncol(pairs))) {
  s  <- meta_18S$Site %in% pairs[, i]
  set.seed(42)
  pw <- adonis2(as.dist(bc_mat_18S[s, s]) ~ Site, data = droplevels(meta_18S[s, ]),
                permutations = n_perm_permanova)
  pw_site_18S[i, c("F", "R2", "p")] <- c(pw$F[1], pw$R2[1], pw$`Pr(>F)`[1])
}
pw_site_18S$p_BH <- p.adjust(pw_site_18S$p, method = "BH")

pairwise <- rbind(pw_geno_16S, pw_site_16S, pw_geno_18S, pw_site_18S)
pairwise$F  <- round(pairwise$F, 4)
pairwise$R2 <- round(pairwise$R2, 4)
pairwise
write.csv(pairwise, file.path(dir_out, "PERMANOVA_pairwise_BH.csv"), row.names = FALSE)


# -----------------------------------------------------------------------------
# 8. PERMDISP (betadisper, 999 permutations) (Table 1)
# -----------------------------------------------------------------------------
# Distance of each sample to its group centroid in PCoA space.

set.seed(42); bd_site_16S <- betadisper(bc_16S, meta_16S$Site,     type = "centroid"); pd_site_16S <- permutest(bd_site_16S, permutations = n_perm_permdisp)
set.seed(42); bd_geno_16S <- betadisper(bc_16S, meta_16S$Genotype, type = "centroid"); pd_geno_16S <- permutest(bd_geno_16S, permutations = n_perm_permdisp)
set.seed(42); bd_site_18S <- betadisper(bc_18S, meta_18S$Site,     type = "centroid"); pd_site_18S <- permutest(bd_site_18S, permutations = n_perm_permdisp)
set.seed(42); bd_geno_18S <- betadisper(bc_18S, meta_18S$Genotype, type = "centroid"); pd_geno_18S <- permutest(bd_geno_18S, permutations = n_perm_permdisp)

permdisp <- data.frame(
  Domain = c("Bacteria", "Bacteria", "Eukarya", "Eukarya"),
  Factor = c("Site", "Genotype", "Site", "Genotype"),
  F = round(c(pd_site_16S$tab$F[1], pd_geno_16S$tab$F[1], pd_site_18S$tab$F[1], pd_geno_18S$tab$F[1]), 4),
  p = c(pd_site_16S$tab$`Pr(>F)`[1], pd_geno_16S$tab$`Pr(>F)`[1],
        pd_site_18S$tab$`Pr(>F)`[1], pd_geno_18S$tab$`Pr(>F)`[1]))
permdisp
write.csv(permdisp, file.path(dir_out, "Table1_PERMDISP.csv"), row.names = FALSE)

# Mean distance to centroid per group
dist_centroid <- rbind(
  data.frame(Domain = "Bacteria", Factor = "Site",     Group = levels(meta_16S$Site),     Mean_distance = round(tapply(bd_site_16S$distances, meta_16S$Site, mean), 4)),
  data.frame(Domain = "Bacteria", Factor = "Genotype", Group = levels(meta_16S$Genotype), Mean_distance = round(tapply(bd_geno_16S$distances, meta_16S$Genotype, mean), 4)),
  data.frame(Domain = "Eukarya",  Factor = "Site",     Group = levels(meta_18S$Site),     Mean_distance = round(tapply(bd_site_18S$distances, meta_18S$Site, mean), 4)),
  data.frame(Domain = "Eukarya",  Factor = "Genotype", Group = levels(meta_18S$Genotype), Mean_distance = round(tapply(bd_geno_18S$distances, meta_18S$Genotype, mean), 4)))
dist_centroid
write.csv(dist_centroid, file.path(dir_out, "PERMDISP_distance_to_centroid.csv"), row.names = FALSE)


# -----------------------------------------------------------------------------
# 9. R SESSION
# -----------------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(dir_out, "sessionInfo.txt"))
