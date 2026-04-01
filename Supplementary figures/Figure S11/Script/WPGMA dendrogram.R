# ============================================================
# EcoPlate Sample Clustering using WPGMA
# ============================================================

rm(list = ls())

library(tidyverse)

# -----------------------------
# Read EcoPlate growth data
# -----------------------------
df <- read.csv(
  "Supplementary figures/Figure S11/Raw file/ecoplate maximum growth rates.csv",
  check.names = FALSE
)

# -----------------------------
# Clean data
# -----------------------------
df_clean <- df %>%
  mutate(
    Substrate = gsub("\n", " ", Substrate)   # remove line breaks
  ) %>%
  select(Substrate, Treatment, mean)

# -----------------------------
# Convert to matrix
# -----------------------------
heat_df <- df_clean %>%
  pivot_wider(
    names_from = Treatment,
    values_from = mean
  )

heat_mat <- heat_df %>%
  column_to_rownames("Substrate") %>%
  as.matrix()

# -----------------------------
# Calculate Euclidean distance
# -----------------------------
dist_samples <- dist(t(heat_mat), method = "euclidean")

# -----------------------------
# WPGMA clustering
# -----------------------------
hc <- hclust(dist_samples, method = "mcquitty")

# -----------------------------
# Plot dendrogram
# -----------------------------
plot(
  hc,
  xlab = "Group",
  ylab = "Distance",
  hang = -1,
  cex = 1.2
)




