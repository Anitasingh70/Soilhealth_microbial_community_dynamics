
# ============================================================
# EcoPlate Sample Clustering Dendrogram
# Author: Anita Singh
# ============================================================

library(tidyverse)

# ------------------------------
# Read data
# ------------------------------
df <- read.csv(
  "/home/student7/Downloads/ecoplate maximum growth rates.csv",
  check.names = FALSE
)


# ------------------------------
# Clean data
# ------------------------------
df_clean <- df %>%
  mutate(
    Substrate = gsub("\n", " ", Substrate)
  ) %>%
  select(Substrate, Treatment, mean)

# ------------------------------
# Convert to matrix
# ------------------------------
heat_df <- df_clean %>%
  pivot_wider(
    names_from = Treatment,
    values_from = mean
  )

heat_mat <- heat_df %>%
  column_to_rownames("Substrate") %>%
  as.matrix()

# ------------------------------
# Cluster samples (columns)
# ------------------------------
sample_dist <- dist(t(heat_mat))     # distance between samples
sample_clust <- hclust(sample_dist)  # hierarchical clustering

# ------------------------------
# Plot dendrogram
# ------------------------------
plot(
  sample_clust,
  xlab = "",
  sub = "",
  ylab = "Distance",
  cex = 1.2
)








# ============================================================
# EcoPlate Sample Clustering using WPGMA
# Author: Anita Singh
# ============================================================


rm(list = ls())

library(tidyverse)

# -----------------------------
# Read EcoPlate growth data
# -----------------------------
df <- read.csv(
  "/home/student7/Downloads/ecoplate maximum growth rates.csv",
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
  main = "WPGMA Dendrogram of Microbial Functional Profiles",
  xlab = "Treatments",
  ylab = "Distance",
  hang = -1,
  cex = 1.2
)




