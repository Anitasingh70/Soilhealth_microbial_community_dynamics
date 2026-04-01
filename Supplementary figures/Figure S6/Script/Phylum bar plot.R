
# ============================================================
# Top 10 Phylum-Level Relative Abundance Bar Plot 
# ============================================================
# Description:
# This script generates a faceted stacked bar plot showing the
# top 10 bacterial phyla across soil types and treatments using
# the microeco package.
#
# Faceting: Soil type × Treatment
# Taxonomic rank: Phylum
# ============================================================

# ------------------------------
# 1. Load required libraries
# ------------------------------
library(dplyr)
library(readr)
library(microeco)
library(ggplot2)
library(ggrepel)

# ------------------------------
# 2. Read input files
# ------------------------------
# ASV / OTU table (rows = taxa, columns = samples)
asv <- read.csv(
  "Supplementary figures/Figure S6/Raw file/OTU.csv",
  row.names = 1,
  check.names = FALSE
)

# Sample metadata
meta <- read.csv(
  "Supplementary figures/Figure S6/Raw file/metadata.csv",
  row.names = 1,
  check.names = FALSE
)

# Taxonomy table
tax <- read.csv(
  "Supplementary figures/Figure S6/Raw file/ASV plus taxonomy.csv",
  row.names = 1,
  check.names = FALSE
)

# ------------------------------
# 3. Quick dimension checks
# ------------------------------
cat("ASV table dimensions:", dim(asv), "\n")
cat("Metadata dimensions:", dim(meta), "\n")
cat("Taxonomy dimensions:", dim(tax), "\n")

# ------------------------------
# 4. Preview data
# ------------------------------
head(asv[, 1:6])
head(meta)
head(tax)

# ------------------------------
# 5. Check sample name alignment
# ------------------------------
cat("Samples in ASV but not in metadata:\n")
print(setdiff(colnames(asv), rownames(meta)))

cat("Samples in metadata but not in ASV:\n")
print(setdiff(rownames(meta), colnames(asv)))

# ------------------------------
# 6. Check taxonomy alignment
# ------------------------------
cat("Taxa in ASV but not in taxonomy:\n")
print(setdiff(rownames(asv), rownames(tax)))

cat("Taxa in taxonomy but not in ASV:\n")
print(setdiff(rownames(tax), rownames(asv)))

# ------------------------------
# 7. Clean metadata column names
# ------------------------------
# Replace spaces with underscores for microeco compatibility
colnames(meta) <- gsub(" ", "_", colnames(meta))
print(colnames(meta))

# ------------------------------
# 8. Create microeco microtable object
# ------------------------------
mt <- microtable$new(
  otu_table    = asv,
  tax_table    = tax,
  sample_table = meta
)

# Tidy dataset and calculate relative abundances
mt$tidy_dataset()
mt$cal_abund()

# Inspect available taxonomic abundance tables
names(mt$taxa_abund)

# ------------------------------
# 9. Create combined grouping variable
# ------------------------------
# Combine soil type and treatment for downstream use
mt$sample_table$Soil_Treat <- paste(
  mt$sample_table$Soiltype,
  mt$sample_table$Treatment,
  sep = "_"
)

# ============================================================
# Phylum-Level Relative Abundance Analysis
# ============================================================

# ------------------------------
# 10. Transform data to Phylum level
# ------------------------------
t_phylum <- trans_abund$new(
  dataset = mt,
  taxrank = "Phylum",
  ntaxa   = 10          # Top 10 most abundant phyla
)

# ------------------------------
# 11. Generate stacked bar plot
# ------------------------------
bar_phylum <- t_phylum$plot_bar(
  others_color        = "grey70",
  facet               = c("Soiltype", "Treatment"),
  xtext_keep          = FALSE,
  legend_text_italic  = TRUE,
  barwidth            = 0.9
)

# ------------------------------
# 12. Add bar borders and refine theme
# ------------------------------
bar_phylum <- bar_phylum +
  geom_bar(
    stat     = "identity",
    position = "stack",
    color    = "black",
    linewidth = 0.2
  ) +
  theme(
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    
    axis.text.y  = element_text(color = "black", face = "bold", size = 12),
    axis.title.x = element_text(color = "black", face = "bold", size = 14),
    axis.title.y = element_text(color = "black", face = "bold", size = 14),
    
    strip.text   = element_text(color = "black", face = "bold", size = 13),
    
    legend.text  = element_text(
      color = "black",
      face  = "bold.italic",
      size  = 12
    ),
    legend.title = element_text(
      color = "black",
      face  = "bold",
      size  = 13
    )
  ) +
  labs(fill = "Phylum") +
  guides(fill = guide_legend(ncol = 1))

# ------------------------------
# 13. Display plot
# ------------------------------
print(bar_phylum)

# ------------------------------
# 14. Save high-resolution figure
# ------------------------------
ggsave(
  filename = "Figures/S6_top10phylum_barplot_faceted.png",
  plot     = bar_phylum,
  width    = 15,
  height   = 8,
  dpi      = 600
)

