###############################################################################
# PCA BIPLOT OF SOIL PROPERTIES & ENZYME ACTIVITY
###############################################################################

# Load required libraries
library(tidyverse)
library(ggrepel)

###############################################################################
# 1. Load metadata file
###############################################################################

# File path (modify if needed)
meta_path <- "/home/student7/Documents/AnitaSingh/soilmetadata.csv"

# Read metadata
soil <- read.csv(meta_path)
head(soil)

###############################################################################
# 2. Select numeric soil properties for PCA
###############################################################################

soil_props <- soil %>%
  select(
    pH, EC, ORP, Fe, AP, NitrateN, AmmoniaN, TotalN, SOC,
    Dehydrogenase, Phosphatase, Urease
  )

###############################################################################
# 3. Run PCA (scaling recommended)
###############################################################################

pca_res <- prcomp(soil_props, center = TRUE, scale. = TRUE)

# Extract scores (sample positions)
scores <- as.data.frame(pca_res$x)
scores <- cbind(scores, soil[, c("Code", "Soiltype", "Treatment")])

# Extract loadings (variable arrows)
loadings <- as.data.frame(pca_res$rotation)
loadings$Variable <- rownames(loadings)

###############################################################################
# 4. Scale the loading arrows automatically
###############################################################################

arrow_factor <- min(
  (max(scores$PC1) - min(scores$PC1)) / (max(loadings$PC1) - min(loadings$PC1)),
  (max(scores$PC2) - min(scores$PC2)) / (max(loadings$PC2) - min(loadings$PC2))
) * 0.7

loadings_scaled <- loadings %>%
  mutate(
    PC1 = PC1 * arrow_factor,
    PC2 = PC2 * arrow_factor
  )

###############################################################################
# 5. Plot PCA biplot
###############################################################################

p <- ggplot(scores, aes(x = PC1, y = PC2, color = Soiltype, shape = Treatment)) +
  
  # Jittered sample points
  geom_jitter(size = 5, alpha = 0.85, width = 0.15, height = 0.15) +
  
  # Loading arrows
  geom_segment(
    data = loadings_scaled,
    aes(x = 0, y = 0, xend = PC1, yend = PC2),
    inherit.aes = FALSE,
    arrow = arrow(length = unit(0.25, "cm")),
    color = "black"
  ) +
  
  # Loading labels with ggrepel
  geom_text_repel(
    data = loadings_scaled,
    aes(x = PC1, y = PC2, label = Variable),
    inherit.aes = FALSE,
    color = "black",
    fontface = "bold",
    size = 6,
    segment.color = "gray50",
    box.padding = 0.5,
    max.overlaps = Inf
  ) +
  
  # Axis labels with explained variance
  labs(
    title = "PCA Biplot of Soil Properties",
    x = paste0("PC1 (", round(summary(pca_res)$importance[2,1] * 100, 1), "%)"),
    y = paste0("PC2 (", round(summary(pca_res)$importance[2,2] * 100, 1), "%)"),
    color = "Soil Type",
    shape = "Treatment"
  ) +
  
  # Clean theme
  theme_minimal(base_size = 14) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text  = element_text(face = "bold", color = "black"),
    legend.title = element_text(face = "bold", color = "black"),
    legend.text  = element_text(face = "bold", color = "black"),
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5)
  )

print(p)

###############################################################################
# 6. Save high-resolution PNG output
###############################################################################

ggsave(
  filename = "PCA_biplot.png",
  plot = p,
  width = 12,
  height = 8,
  dpi = 600
)

###############################################################################


