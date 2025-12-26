##Mantel test for community data and Biolog ecoplate data 

# --- Load packages ---
library(vegan)
library(tidyverse)

# --- File paths ---
asv_path  <- "/home/student7/Documents/AnitaSingh/Average relative abundance.csv"
eco_path  <- "/home/student7/Documents/AnitaSingh/Biolog ecoplate max growth rate.csv"

# --- Step 1: Read files ---
asv <- read.csv(asv_path, header = TRUE, row.names = 1, check.names = FALSE)
eco <- read.csv(eco_path, header = TRUE, row.names = 1, check.names = FALSE)

# --- Step 2: Extract only relative abundance columns ---
# Columns containing treatments (C_R, C_V, C_J, O_V, O_R, O_J, N_J, N_R, N_V)
asv_abund <- asv %>%
  dplyr::select(C_R, C_V, C_J, O_V, O_R, O_J, N_J, N_R, N_V)

# --- Step 3: Transpose ASV data so treatments are rows ---
asv_t <- t(asv_abund)

# Check row names — should now be treatments
rownames(asv_t)

# --- Step 4: Ensure treatment names match between ASV and Ecoplate ---
common_treats <- intersect(rownames(asv_t), rownames(eco))
asv_t <- asv_t[common_treats, ]
eco   <- eco[common_treats, ]

# --- Step 5: Replace NA values in Ecoplate data ---
eco[is.na(eco)] <- 0   # or you could use mean imputation if appropriate

# --- Step 6: Calculate distance matrices ---
asv_dist <- vegdist(asv_t, method = "bray")       # Bray–Curtis for microbial composition
eco_dist <- dist(eco, method = "euclidean")       # Euclidean for functional (Biolog) data

# --- Step 7: Mantel test ---
set.seed(123)
mantel_result <- mantel(asv_dist, eco_dist, method = "spearman", permutations = 9999)

# --- Step 8: Output results ---
cat("\nMantel test results:\n")
cat("Mantel statistic r =", mantel_result$statistic, "\n")
cat("Significance p =", mantel_result$signif, "\n")

# --- Mantel correlation visualization ---
mantel_df <- data.frame(
  BrayCurtis = as.vector(as.dist(asv_dist)),
  Euclidean  = as.vector(as.dist(eco_dist))
)

ggplot(mantel_df, aes(x = BrayCurtis, y = Euclidean)) +
  geom_point(size = 3, color = "steelblue") +
  geom_smooth(method = "lm", se = TRUE, color = "darkred") +
  theme_minimal(base_size = 14) +
  labs(
    title = "Mantel Test Correlation",
    subtitle = paste("Spearman r =", round(mantel_result$statistic, 3),
                     ", p =", mantel_result$signif),
    x = "Bray–Curtis Distance (ASV composition)",
    y = "Euclidean Distance (Biolog Ecoplate)"
  )

# --- Save Mantel correlation scatterplot ---
ggsave(
  filename = "/home/student7/Documents/AnitaSingh/Mantel_correlation_plot.png",
  plot = last_plot(),           # saves the most recent ggplot (your Mantel plot)
  width = 10, height = 6,        # size in inches
  dpi = 600                     # high-resolution output
)

