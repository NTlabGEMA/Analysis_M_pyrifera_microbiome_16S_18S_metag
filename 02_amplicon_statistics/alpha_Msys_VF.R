# =============================================================================
# alpha_Msys_VF.R
# Alfa Diversity (Shannon) of bacteria (16S) and microeukaria (18S)
# asociated to Macrocystis pyrifera
#
# 
# Datos de entrada (data/raw/):
#   16S: Samp_ASV_Ab_16S.csv, Samp_metadata_16S.csv
#   18S: Samp_ASV_Ab_18S.csv, Samp_metadata_18S.csv
#
# Salidas: results/alpha_Msys_VF/
#
# =============================================================================
# -----------------------------------------------------------------------------
# 1. PAQUETES Y PARÁMETROS
# -----------------------------------------------------------------------------

library(here)          # rutas relativas al proyecto
library(vegan)         # índice de Shannon
library(glmmTMB)       # GLMM
library(MuMIn)         # AICc
library(car)           # prueba de Levene
library(FSA)           # prueba de Dunn
library(multcompView)  # letras de grupos para la figura
library(ggplot2)
library(patchwork)

dir_out <- here("results", "alpha_Msys_VF")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

orden_genotipo  <- c("North", "Center", "South")
orden_morfotipo <- c("Integrifolia", "Pyrifera")
orden_sitio     <- c("Las Docas (N)", "Algarrobo (N)", "Navidad (C)", "Topocalma (C)",
                     "Pargua (C)", "Los Chonos (C)", "Ilque (S)", "San Antonio (S)")

col_sitio    <- c("Las Docas (N)" = "#F2b6b6", "Algarrobo (N)" = "#bd6464",
                  "Navidad (C)" = "#d4c84d",   "Topocalma (C)" = "#f5f0b0",
                  "Pargua (C)" = "#8a9e3b",    "Los Chonos (C)" = "#5e7029",
                  "Ilque (S)" = "#2c5977",     "San Antonio (S)" = "#a8bfcc")


# -----------------------------------------------------------------------------
# 2. DATA
# -----------------------------------------------------------------------------
# --- Bacteria (16S) ---
asv_16S  <- read.csv(here("data", "raw", "16S", "Samp_ASV_Ab_16S.csv"), sep = ";",
                     row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM")
meta_16S <- read.csv(here("data", "raw", "16S", "Samp_metadata_16S.csv"), sep = ";",
                     check.names = FALSE, fileEncoding = "UTF-8-BOM")
meta_16S <- meta_16S[match(colnames(asv_16S), meta_16S$Sample), ]
stopifnot(identical(meta_16S$Sample, colnames(asv_16S)))
meta_16S$Site       <- factor(meta_16S$Site,       levels = orden_sitio)
meta_16S$Genotype   <- factor(meta_16S$Genotype,   levels = orden_genotipo)
meta_16S$Morphotype <- factor(meta_16S$Morphotype, levels = orden_morfotipo)

# --- Microeucariontes (18S) ---
asv_18S  <- read.csv(here("data", "raw", "18S", "Samp_ASV_Ab_18S.csv"), sep = ";",
                     row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM")
meta_18S <- read.csv(here("data", "raw", "18S", "Samp_metadata_18S.csv"), sep = ";",
                     check.names = FALSE, fileEncoding = "UTF-8-BOM")
meta_18S <- meta_18S[match(colnames(asv_18S), meta_18S$Sample), ]
stopifnot(identical(meta_18S$Sample, colnames(asv_18S)))
meta_18S$Site       <- factor(meta_18S$Site,       levels = intersect(orden_sitio, meta_18S$Site))
meta_18S$Genotype   <- factor(meta_18S$Genotype,   levels = orden_genotipo)
meta_18S$Morphotype <- factor(meta_18S$Morphotype, levels = orden_morfotipo)


# -----------------------------------------------------------------------------
# 3. ASV LEVEL SHANNON DIVERSITY 
# -----------------------------------------------------------------------------
# vegan::diversity() requiere muestras en filas; calcula las proporciones de
# cada ASV dentro de la muestra (H' = -sum p ln p).

alfa_16S <- data.frame(meta_16S, H = diversity(t(asv_16S), index = "shannon"))
alfa_18S <- data.frame(meta_18S, H = diversity(t(asv_18S), index = "shannon"))

write.csv(alfa_16S, file.path(dir_out, "Shannon_16S.csv"), row.names = FALSE)
write.csv(alfa_18S, file.path(dir_out, "Shannon_18S.csv"), row.names = FALSE)


# -----------------------------------------------------------------------------
# 4. MODELOS CANDIDATOS Y SELECCIÓN POR AICc (Tabla S5)
# -----------------------------------------------------------------------------
#   m0  intercepto            + (1 | sitio)   GLMM
#   m1  genotipo              + (1 | sitio)   GLMM
#   m2  morfotipo             + (1 | sitio)   GLMM
#   m3  genotipo + morfotipo  + (1 | sitio)   GLMM
#   m4  genotipo x morfotipo  + (1 | sitio)   GLMM
#   m5  genotipo                              GLM
#   m6  sitio                                 GLM
# Modelos gaussianos ajustados por máxima verosimilitud (REML = FALSE) para
# poder compararlos por AICc. rank_check = "adjust" descarta los términos no
# estimables (Integrifolia solo existe en el cluster Norte).

control_glmm <- glmmTMBControl(rank_check = "adjust")

# --- 4.1 Bacterias ---
m0_16S <- glmmTMB(H ~ 1 + (1 | Site),                     data = alfa_16S, REML = FALSE, control = control_glmm)
m1_16S <- glmmTMB(H ~ Genotype + (1 | Site),              data = alfa_16S, REML = FALSE, control = control_glmm)
m2_16S <- glmmTMB(H ~ Morphotype + (1 | Site),            data = alfa_16S, REML = FALSE, control = control_glmm)
m3_16S <- glmmTMB(H ~ Genotype + Morphotype + (1 | Site), data = alfa_16S, REML = FALSE, control = control_glmm)
m4_16S <- glmmTMB(H ~ Genotype * Morphotype + (1 | Site), data = alfa_16S, REML = FALSE, control = control_glmm)
m5_16S <- lm(H ~ Genotype, data = alfa_16S)
m6_16S <- lm(H ~ Site,     data = alfa_16S)

aicc_16S <- data.frame(
  Model = c("m0", "m1", "m2", "m3", "m4", "m5", "m6"),
  AICc  = c(AICc(m0_16S), AICc(m1_16S), AICc(m2_16S), AICc(m3_16S),
            AICc(m4_16S), AICc(m5_16S), AICc(m6_16S)))
aicc_16S$dAICc  <- aicc_16S$AICc - min(aicc_16S$AICc)
aicc_16S$Weight <- exp(-0.5 * aicc_16S$dAICc) / sum(exp(-0.5 * aicc_16S$dAICc))
aicc_16S

# --- 4.2 Microeucariontes ---
m0_18S <- glmmTMB(H ~ 1 + (1 | Site),                     data = alfa_18S, REML = FALSE, control = control_glmm)
m1_18S <- glmmTMB(H ~ Genotype + (1 | Site),              data = alfa_18S, REML = FALSE, control = control_glmm)
m2_18S <- glmmTMB(H ~ Morphotype + (1 | Site),            data = alfa_18S, REML = FALSE, control = control_glmm)
m3_18S <- glmmTMB(H ~ Genotype + Morphotype + (1 | Site), data = alfa_18S, REML = FALSE, control = control_glmm)
m4_18S <- glmmTMB(H ~ Genotype * Morphotype + (1 | Site), data = alfa_18S, REML = FALSE, control = control_glmm)
m5_18S <- lm(H ~ Genotype, data = alfa_18S)
m6_18S <- lm(H ~ Site,     data = alfa_18S)

aicc_18S <- data.frame(
  Model = c("m0", "m1", "m2", "m3", "m4", "m5", "m6"),
  AICc  = c(AICc(m0_18S), AICc(m1_18S), AICc(m2_18S), AICc(m3_18S),
            AICc(m4_18S), AICc(m5_18S), AICc(m6_18S)))
aicc_18S$dAICc  <- aicc_18S$AICc - min(aicc_18S$AICc)
aicc_18S$Weight <- exp(-0.5 * aicc_18S$dAICc) / sum(exp(-0.5 * aicc_18S$dAICc))
aicc_18S

# --- 4.3 Tabla S5 ---
tabla_S5 <- data.frame(
  Model          = aicc_16S$Model,
  Fixed_effects  = c("Intercept only", "Genotype", "Morphotype", "Genotype + Morphotype",
                     "Genotype + Morphotype + interaction", "Genotype", "Site"),
  Random_effects = c("Site", "Site", "Site", "Site", "Site", "-", "-"),
  Bacteria_AICc   = round(aicc_16S$AICc, 2),
  Bacteria_dAICc  = round(aicc_16S$dAICc, 2),
  Bacteria_Weight = round(aicc_16S$Weight, 3),
  Eukarya_AICc    = round(aicc_18S$AICc, 2),
  Eukarya_dAICc   = round(aicc_18S$dAICc, 2),
  Eukarya_Weight  = round(aicc_18S$Weight, 3))
tabla_S5
write.csv(tabla_S5, file.path(dir_out, "TableS5_AICc.csv"), row.names = FALSE)

# Mejor modelo (menor AICc) -> se usa para la inferencia
tabla_S5$Model[which.min(tabla_S5$Bacteria_AICc)]   # m6: sitio
tabla_S5$Model[which.min(tabla_S5$Eukarya_AICc)]    # m5: genotipo


# -----------------------------------------------------------------------------
# 5. SUPUESTOS DEL ANOVA (mejor modelo de cada dominio; alfa = 0,05)
# -----------------------------------------------------------------------------

# --- 5.1 Bacterias: H ~ Site (m6) ---
sw_16S  <- shapiro.test(residuals(m6_16S))
bar_16S <- bartlett.test(H ~ Site, data = alfa_16S)
lev_16S <- leveneTest(H ~ Site, data = alfa_16S, center = median)

# --- 5.2 Microeucariontes: H ~ Genotype (m5) ---
sw_18S  <- shapiro.test(residuals(m5_18S))
bar_18S <- bartlett.test(H ~ Genotype, data = alfa_18S)
lev_18S <- leveneTest(H ~ Genotype, data = alfa_18S, center = median)

# --- 5.3 Microbial eukaryotes: H ~ Site (m6), for Fig. S1B ---
sw_18S_site  <- shapiro.test(residuals(m6_18S))
bar_18S_site <- bartlett.test(H ~ Site, data = alfa_18S)
lev_18S_site <- leveneTest(H ~ Site, data = alfa_18S, center = median)

supuestos <- data.frame(
  Domain      = c("Bacteria", "Eukarya", "Eukarya"),
  Model       = c("m6 (Site)", "m5 (Genotype)", "m6 (Site)"),
  Shapiro_W   = round(c(sw_16S$statistic, sw_18S$statistic, sw_18S_site$statistic), 4),
  Shapiro_p   = round(c(sw_16S$p.value,   sw_18S$p.value,   sw_18S_site$p.value), 4),
  Bartlett_K2 = round(c(bar_16S$statistic, bar_18S$statistic, bar_18S_site$statistic), 4),
  Bartlett_p  = round(c(bar_16S$p.value,   bar_18S$p.value,   bar_18S_site$p.value), 4),
  Levene_F    = round(c(lev_16S$`F value`[1], lev_18S$`F value`[1], lev_18S_site$`F value`[1]), 4),
  Levene_p    = round(c(lev_16S$`Pr(>F)`[1],  lev_18S$`Pr(>F)`[1],  lev_18S_site$`Pr(>F)`[1]), 4))
supuestos
write.csv(supuestos, file.path(dir_out, "Assumptions.csv"), row.names = FALSE)


# -----------------------------------------------------------------------------
# 6. KRUSKAL-WALLIS Y DUNN (BONFERRONI)
# -----------------------------------------------------------------------------

# --- 6.1 Bacterias por sitio ---
kw_16S   <- kruskal.test(H ~ Site, data = alfa_16S)
dunn_16S <- dunnTest(H ~ Site, data = alfa_16S, method = "bonferroni")$res
kw_16S
dunn_16S

# --- 6.2 Microeucariontes por genotipo ---
kw_18S   <- kruskal.test(H ~ Genotype, data = alfa_18S)
dunn_18S <- dunnTest(H ~ Genotype, data = alfa_18S, method = "bonferroni")$res
kw_18S
dunn_18S

# --- 6.3 Microbial eukaryotes by site (Fig. S1B) ---
kw_18S_site   <- kruskal.test(H ~ Site, data = alfa_18S)
dunn_18S_site <- dunnTest(H ~ Site, data = alfa_18S, method = "bonferroni")$res
kw_18S_site
dunn_18S_site

kruskal <- data.frame(
  Domain = c("Bacteria", "Eukarya", "Eukarya"),
  Factor = c("Site", "Genotype", "Site"),
  H      = round(c(kw_16S$statistic, kw_18S$statistic, kw_18S_site$statistic), 4),
  df     = c(kw_16S$parameter, kw_18S$parameter, kw_18S_site$parameter),
  p      = signif(c(kw_16S$p.value, kw_18S$p.value, kw_18S_site$p.value), 4))
kruskal
write.csv(kruskal, file.path(dir_out, "KruskalWallis.csv"), row.names = FALSE)
write.csv(dunn_16S, file.path(dir_out, "Dunn_Bonferroni_16S_Site.csv"), row.names = FALSE)
write.csv(dunn_18S, file.path(dir_out, "Dunn_Bonferroni_18S_Genotype.csv"), row.names = FALSE)
write.csv(dunn_18S_site, file.path(dir_out, "Dunn_Bonferroni_18S_Site.csv"), row.names = FALSE)

# Letras de grupos (p corregido < 0,05); multcompLetters requiere nombres sin espacios
p_16S <- dunn_16S$P.adj
names(p_16S) <- gsub(" ", "", dunn_16S$Comparison)
letras_16S <- multcompLetters(p_16S, threshold = 0.05)$Letters

p_18S_site <- dunn_18S_site$P.adj
names(p_18S_site) <- gsub(" ", "", dunn_18S_site$Comparison)
letras_18S_site <- multcompLetters(p_18S_site, threshold = 0.05)$Letters


# -----------------------------------------------------------------------------
# 7. FIGURA S1A-B
# -----------------------------------------------------------------------------

# --- Panel A: bacterias por sitio ---
letras_A <- data.frame(Site = levels(alfa_16S$Site),
                       y = tapply(alfa_16S$H, alfa_16S$Site, max) + 0.25)
letras_A$letra <- letras_16S[gsub(" ", "", letras_A$Site)]

panel_A <- ggplot(alfa_16S, aes(x = Site, y = H, fill = Site)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.6) +
  geom_text(data = letras_A, aes(x = Site, y = y, label = letra), inherit.aes = FALSE) +
  scale_fill_manual(values = col_sitio, guide = "none") +
  labs(title = "A. Bacteria", x = NULL, y = "Shannon (H')") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# --- Panel B: microbial eukaryotes by site ---
letras_B <- data.frame(Site = levels(alfa_18S$Site),
                       y = tapply(alfa_18S$H, alfa_18S$Site, max) + 0.15)
letras_B$letra <- letras_18S_site[gsub(" ", "", letras_B$Site)]

panel_B <- ggplot(alfa_18S, aes(x = Site, y = H, fill = Site)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.6) +
  geom_text(data = letras_B, aes(x = Site, y = y, label = letra), inherit.aes = FALSE) +
  scale_fill_manual(values = col_sitio, guide = "none") +
  labs(title = "B. Microbial eukaryotes", x = NULL, y = "Shannon (H')") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

fig_S1AB <- panel_A + panel_B + plot_layout(widths = c(8, 7))
fig_S1AB
ggsave(file.path(dir_out, "FigS1AB_Shannon.svg"), fig_S1AB, width = 13, height = 5)


# -----------------------------------------------------------------------------
# 8. SESIÓN DE R
# -----------------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(dir_out, "sessionInfo.txt"))
