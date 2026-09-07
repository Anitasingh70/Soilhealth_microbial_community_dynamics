#***********************************************************
#*   Spearman Correlation: Phylum/Class vs Edaphic Variables
#***********************************************************

rm(list = ls())

# -----------------------------
# Load packages
# -----------------------------
library(dplyr)
library(Hmisc)
library(reshape2)
library(pheatmap)

# -----------------------------
# Load data
# -----------------------------
tax <- read.csv("Supplementary tables/Table S13/Raw file/ASVtaxonomy relative abundance (2).csv",
                row.names = 1, check.names = FALSE)

meta <- read.csv("Supplementary tables/Table S13/Raw file/soilmetadata (2).csv",
                 row.names = 1, check.names = FALSE)

# =========================================================
#                PHYLUM-LEVEL ANALYSIS
# =========================================================

# -----------------------------
# 1. Aggregate ASVs → Phylum
# -----------------------------
abundance_phy <- tax %>%
  select(Phylum, starts_with("C_"), starts_with("O_"), starts_with("N_"))

phyla_abund <- abundance_phy %>%
  group_by(Phylum) %>%
  summarise(across(where(is.numeric), sum))

# Format matrix
phyla_abund <- as.data.frame(phyla_abund)
rownames(phyla_abund) <- phyla_abund$Phylum
phyla_abund$Phylum <- NULL

# Transpose → samples as rows
phyla_mat <- t(as.matrix(phyla_abund))
phyla_mat <- as.data.frame(phyla_mat)

# -----------------------------
# 2. Filter phyla (>1%)
# -----------------------------
phyla_mean <- colMeans(phyla_mat)
phyla_keep <- phyla_mean[phyla_mean > 0.01]

phyla_mat_filt <- phyla_mat[, names(phyla_keep)]

# -----------------------------
# 3. Prepare environmental data
# -----------------------------
env <- meta[, c("pH", "EC", "ORP", "Fe", "AP", "NitrateN",
                "AmmoniaN", "Total N", "SOC",
                "Dehydrogenase", "Phosphatase", "Urease")]

env_scaled <- scale(env)

# -----------------------------
# 4. Spearman correlation
# -----------------------------
res_phy <- rcorr(as.matrix(phyla_mat_filt),
                 as.matrix(env_scaled),
                 type = "spearman")

cor_matrix <- res_phy$r
p_matrix   <- res_phy$P

# Extract only phylum vs environment
cor_phy <- cor_matrix[1:ncol(phyla_mat_filt),
                      (ncol(phyla_mat_filt)+1):ncol(cor_matrix)]

p_phy <- p_matrix[1:ncol(phyla_mat_filt),
                  (ncol(phyla_mat_filt)+1):ncol(p_matrix)]

# -----------------------------
# 5. Multiple testing correction (BH)
# -----------------------------
p_phy_adj <- matrix(p.adjust(p_phy, method = "BH"),
                    nrow = nrow(p_phy))

rownames(p_phy_adj) <- rownames(p_phy)
colnames(p_phy_adj) <- colnames(p_phy)

# -----------------------------
# 6. Significance labels
# -----------------------------
sig_phy <- ifelse(p_phy_adj < 0.001, "***",
                  ifelse(p_phy_adj < 0.01, "**",
                         ifelse(p_phy_adj < 0.05, "*", "")))

# -----------------------------
# 7. Save results
# -----------------------------
cor_df <- melt(cor_phy)
p_df   <- melt(p_phy_adj)

colnames(cor_df) <- c("Phylum", "Variable", "R")
colnames(p_df)   <- c("Phylum", "Variable", "P_adj")

phy_final <- merge(cor_df, p_df, by = c("Phylum", "Variable"))

phy_final$Significance <- ifelse(phy_final$P_adj < 0.001, "***",
                                 ifelse(phy_final$P_adj < 0.01, "**",
                                        ifelse(phy_final$P_adj < 0.05, "*", "")))

write.csv(phy_final, "Supplementary tables/Table S13/Output file/phyla_env_spearman_results.csv", row.names = FALSE)

# -----------------------------
# 8. Heatmap (Phylum)
# -----------------------------
pheatmap(cor_phy,
         display_numbers = sig_phy,
         number_color = "black",
         fontsize_number = 10,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         main = "Phylum vs Edaphic Variables")


# =========================================================
#                CLASS-LEVEL ANALYSIS
# =========================================================

# -----------------------------
# 1. Aggregate ASVs → Class
# -----------------------------
abundance_class <- tax %>%
  select(Class, starts_with("C_"), starts_with("O_"), starts_with("N_"))

class_abund <- abundance_class %>%
  group_by(Class) %>%
  summarise(across(where(is.numeric), sum))

# Format matrix
class_abund <- as.data.frame(class_abund)
rownames(class_abund) <- class_abund$Class
class_abund$Class <- NULL

# Transpose
class_mat <- t(as.matrix(class_abund))
class_mat <- as.data.frame(class_mat)

# -----------------------------
# 2. Filter classes (>1%)
# -----------------------------
class_mean <- colMeans(class_mat)
class_keep <- class_mean[class_mean > 0.01]

class_mat_filt <- class_mat[, names(class_keep)]

# -----------------------------
# 3. Spearman correlation
# -----------------------------
res_class <- rcorr(as.matrix(class_mat_filt),
                   as.matrix(env_scaled),
                   type = "spearman")

cor_matrix_c <- res_class$r
p_matrix_c   <- res_class$P

cor_class <- cor_matrix_c[1:ncol(class_mat_filt),
                          (ncol(class_mat_filt)+1):ncol(cor_matrix_c)]

p_class <- p_matrix_c[1:ncol(class_mat_filt),
                      (ncol(class_mat_filt)+1):ncol(p_matrix_c)]

# -----------------------------
# 4. BH correction
# -----------------------------
p_class_adj <- matrix(p.adjust(p_class, method = "BH"),
                      nrow = nrow(p_class))

rownames(p_class_adj) <- rownames(p_class)
colnames(p_class_adj) <- colnames(p_class)

# -----------------------------
# 5. Significance labels
# -----------------------------
sig_class <- ifelse(p_class_adj < 0.001, "***",
                    ifelse(p_class_adj < 0.01, "**",
                           ifelse(p_class_adj < 0.05, "*", "")))

# -----------------------------
# 6. Save results
# -----------------------------
cor_df_c <- melt(cor_class)
p_df_c   <- melt(p_class_adj)

colnames(cor_df_c) <- c("Class", "Variable", "R")
colnames(p_df_c)   <- c("Class", "Variable", "P_adj")

class_final <- merge(cor_df_c, p_df_c, by = c("Class", "Variable"))

class_final$Significance <- ifelse(class_final$P_adj < 0.001, "***",
                                   ifelse(class_final$P_adj < 0.01, "**",
                                          ifelse(class_final$P_adj < 0.05, "*", "")))

write.csv(class_final, "Supplementary tables/Table S13/Output file/class_env_spearman_results.csv", row.names = FALSE)

# -----------------------------
# 7. Heatmap (Class)
# -----------------------------
pheatmap(cor_class,
         display_numbers = sig_class,
         number_color = "black",
         fontsize_number = 10,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         main = "Class vs Edaphic Variables")

#***********************************************************
#* END
#***********************************************************
