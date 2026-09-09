# ============================================================
# 1. LOAD REQUIRED LIBRARIES
# ============================================================
library(dplyr)
library(tidyr)
library(ggplot2)
library(RColorBrewer)
library(readr)
library(FSA)
library(rcompanion)
library(scales)

# ============================================================
# 2. READ clean compounds table 
# ============================================================

df <- read_csv(
  "Supplementary figures/Figure S11/S11A/Raw file/clean_compounds.csv",
  show_col_types = FALSE
)

head(df)
colnames(df)
df2 <- as.data.frame(df)

rownames(df2) <- df2$Compound

df2$Compound <- NULL
df_log <- log2(df2 + 1)
mat <- t(df_log)
mat <- as.data.frame(mat)

metadata <- data.frame(
  Sample = rownames(mat)
)

parts <- strsplit(metadata$Sample, "_")

metadata$SoilType <- sapply(parts, `[`, 1)

metadata$Treatment <- sapply(parts, `[`, 2)

metadata$Replicate <- sapply(parts, `[`, 3)
metadata
pca <- prcomp(mat, scale. = TRUE)
scores <- as.data.frame(pca$x)
scores$SoilType <- metadata$SoilType
scores$Treatment <- metadata$Treatment
scores$Replicate <- metadata$Replicate
scores$Sample <- metadata$Sample

ggplot(scores,
       aes(x = PC1,
           y = PC2,
           color = SoilType,
           shape = Treatment)) +
  
  geom_point(size = 4) +
  
  theme_bw(base_size = 16) +
  
  labs(
    x = paste0(
      "PC1 (",
      round(summary(pca)$importance[2,1] * 100, 1),
      "%)"
    ),
    
    y = paste0(
      "PC2 (",
      round(summary(pca)$importance[2,2] * 100, 1),
      "%)"
    )
  ) +
  
  theme(
    # Plot title
    plot.title = element_text(
      size = 18,
      face = "bold",
      color = "black"
    ),
    
    # Axis titles
    axis.title = element_text(
      size = 16,
      face = "bold",
      color = "black"
    ),
    
    # Axis tick labels
    axis.text = element_text(
      size = 14,
      face = "bold",
      color = "black"
    ),
    
    # Legend titles
    legend.title = element_text(
      size = 15,
      face = "bold",
      color = "black"
    ),
    
    # Legend text
    legend.text = element_text(
      size = 15,
      face = "bold",
      color = "black"
    ),
    
    # Axis ticks
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.8
    )
  )

ggsave(
  "PCA_LCMS_Metabolome.png",
  width = 12,
  height = 8,
  dpi = 600,
  bg = "white"
)
