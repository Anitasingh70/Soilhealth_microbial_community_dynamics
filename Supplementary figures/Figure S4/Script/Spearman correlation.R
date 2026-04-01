# ============================================================
# Spearman Correlation Heatmap
# Soil Properties, Enzyme Activities, Plant Parameters
# Author: Anita Singh
# ============================================================

# -------------------------------
# Load Required Libraries
# -------------------------------
library(tidyverse)
library(Hmisc)
library(corrplot)

# -------------------------------
# Load Data
# -------------------------------
data <- read.csv("Supplementary figures/Figure S4/Raw file/edaphic metadata.csv", check.names = FALSE)

# Clean column names
colnames(data) <- make.names(colnames(data))

# -------------------------------
# Select Numeric Variables
# -------------------------------
soil_num <- data %>%
  dplyr::select(
    Biomass.DW, Tillers, Observed.ASVs,
    pH, EC, ORP, Fe, AP,
    NitrateN, AmmoniaN, Total.N,
    SOC, Dehydrogenase, Phosphatase, Urease
  )

# -------------------------------
# Spearman Correlation
# -------------------------------
cor_res <- rcorr(as.matrix(soil_num), type = "spearman")

cor_matrix <- cor_res$r
p_matrix   <- cor_res$P

# -------------------------------
# Benjamini-Hochberg Adjustment
# (adjust only unique comparisons)
# -------------------------------
upper_tri <- upper.tri(p_matrix)

p_adjust <- p.adjust(p_matrix[upper_tri], method = "BH")

p_matrix_adj <- p_matrix
p_matrix_adj[upper_tri] <- p_adjust
p_matrix_adj[t(upper_tri)] <- p_adjust

diag(p_matrix_adj) <- NA

# -------------------------------
# Hierarchical Clustering
# -------------------------------
hc <- hclust(as.dist(1 - cor_matrix))

cor_matrix_ord <- cor_matrix[hc$order, hc$order]
p_matrix_ord   <- p_matrix_adj[hc$order, hc$order]

# -------------------------------
# Plot Heatmap
# -------------------------------
# Make text bold globally
par(font = 2)

corrplot(cor_matrix_ord,
         method = "color",
         type = "full",
         tl.col = "black",
         tl.cex = 0.8,
         col = colorRampPalette(c("blue", "white", "red"))(200),
         p.mat = p_matrix_ord,
         sig.level = c(0.001, 0.01, 0.05),
         insig = "label_sig",
         pch.cex = 1.4,
         pch.col = "black",
         addgrid.col = "black",
         mar = c(0, 0, 1, 0))

# Reset font back to normal
par(font = 1)

# ============================================================
# End of Script
# ============================================================
