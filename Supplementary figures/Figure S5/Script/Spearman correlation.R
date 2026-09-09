# ============================================================
# Spearman Correlation Heatmap
# Soil Properties, Enzyme Activities, Plant Parameters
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
data <- read.csv("Supplementary figures/Figure S5/Raw file/edaphic metadata.csv", check.names = FALSE)
head(data)

# Clean column names
colnames(data) <- make.names(colnames(data))

# -------------------------------
# Select ONLY numeric variables
# -------------------------------
soil_num <- data %>%
  dplyr::select(
    Biomass.DW, Tillers, Observed.ASVs, Shannon,
    pH, EC, ORP, Fe, AP,
    NitrateN, AmmoniaN, Total.N,
    SOC, Dehydrogenase, Phosphatase, Urease
  )

# Ensure everything is numeric
soil_num <- as.data.frame(lapply(soil_num, as.numeric))

# -------------------------------
# Spearman Correlation
# -------------------------------
cor_res <- rcorr(as.matrix(soil_num), type = "spearman")

cor_matrix <- cor_res$r
p_matrix   <- cor_res$P

# -------------------------------
# BH Correction (ONLY once, stable)
# -------------------------------
upper_idx <- which(upper.tri(p_matrix), arr.ind = TRUE)

p_adjust <- p.adjust(p_matrix[upper.tri(p_matrix)], method = "BH")

# Create empty matrix
p_matrix_adj <- matrix(NA, nrow = nrow(p_matrix), ncol = ncol(p_matrix))

# Fill upper triangle
p_matrix_adj[upper.tri(p_matrix_adj)] <- p_adjust

# Mirror to lower triangle
for(i in seq_len(nrow(upper_idx))) {
  r <- upper_idx[i, 1]
  c <- upper_idx[i, 2]
  p_matrix_adj[c, r] <- p_matrix_adj[r, c]
}

# Set diagonal NA
diag(p_matrix_adj) <- NA

# Add names
rownames(p_matrix_adj) <- rownames(p_matrix)
colnames(p_matrix_adj) <- colnames(p_matrix)

# -------------------------------
# OPTIONAL: Cluster variables
# -------------------------------
hc <- hclust(as.dist(1 - cor_matrix))

cor_matrix_ord <- cor_matrix[hc$order, hc$order]
p_matrix_ord   <- p_matrix_adj[hc$order, hc$order]

# -------------------------------
# Plot
# -------------------------------
corrplot(cor_matrix_ord,
         method = "color",
         type = "full",
         tl.col = "black",
         tl.cex = 0.8,
         col = colorRampPalette(c("blue", "white", "red"))(200),
         p.mat = p_matrix_ord,
         sig.level = c(0.001, 0.01, 0.05),
         insig = "label_sig",
         pch.cex = 1.2,
         pch.col = "black",
         addgrid.col = "black")

all(dim(cor_matrix_ord) == dim(p_matrix_ord))
all(colnames(cor_matrix_ord) == colnames(p_matrix_ord))
all(rownames(cor_matrix_ord) == rownames(p_matrix_ord))

# ============================================================
# End of Script
# ============================================================
