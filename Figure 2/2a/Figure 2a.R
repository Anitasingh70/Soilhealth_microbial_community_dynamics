#######################################################################
# Barplot of Class-Level Relative Abundance (Top 30 Classes)
#######################################################################

# ------------------------------
# Load required libraries
# ------------------------------
library(dplyr)
library(readr)
library(microeco)
library(ggplot2)

# ------------------------------
# 1. Read input files
# ------------------------------
asv <- read.csv("/home/student7/Documents/AnitaSingh/OTU.csv",
                row.names = 1, check.names = FALSE)

meta <- read.csv("/home/student7/Documents/AnitaSingh/metadata.csv",
                 row.names = 1, check.names = FALSE)

tax <- read.csv("/home/student7/Documents/AnitaSingh/ASV plus taxonomy.csv",
                row.names = 1, check.names = FALSE)

# ------------------------------
# 2. Quick checks: dimensions
# ------------------------------
cat("ASV table:", dim(asv), "\n")
cat("Metadata:", dim(meta), "\n")
cat("Taxonomy:", dim(tax), "\n")

# Preview ASV and metadata
head(asv[, 1:6])
head(meta)
head(tax)

# ------------------------------
# 3. Check sample name consistency
# ------------------------------
cat("Samples in ASV not in metadata:\n")
print(setdiff(colnames(asv), rownames(meta)))

cat("Samples in metadata not in ASV:\n")
print(setdiff(rownames(meta), colnames(asv)))

# ------------------------------
# 4. Check taxonomy alignment
# ------------------------------
cat("Taxa in ASV not in taxonomy:\n")
print(setdiff(rownames(asv), rownames(tax)))

cat("Taxa in taxonomy not in ASV:\n")
print(setdiff(rownames(tax), rownames(asv)))

# ------------------------------
# 5. Clean metadata column names
# ------------------------------
colnames(meta) <- gsub(" ", "_", colnames(meta))  # Replace spaces with "_"
print(colnames(meta))  # Should be Soiltype, Treatment, Replicate

# ------------------------------
# 6. Create microeco microtable object
# ------------------------------
mt <- microtable$new(
  otu_table = asv,
  tax_table = tax,
  sample_table = meta
)

# Clean dataset & calculate relative abundances
mt$tidy_dataset()
mt$cal_abund()

# ------------------------------
# 7. Transform abundances at Class level (Top 30)
# ------------------------------
t_class <- trans_abund$new(
  dataset = mt,
  taxrank = "Class",
  ntaxa = 30
)

# ------------------------------
# 8. Generate barplot (facet: Soiltype × Treatment)
# ------------------------------
bar_class <- t_class$plot_bar(
  others_color = "grey70",        # Color for "Others"
  facet = c("Soiltype", "Treatment"),
  xtext_keep = FALSE,             # Remove sample names from x-axis
  legend_text_italic = TRUE,      # Italicize Class names
  barwidth = 0.9
)

# ------------------------------
# 9. Add styling & black borders for clarity
# ------------------------------
bar_class <- bar_class +
  geom_bar(
    stat = "identity",
    position = "stack",
    color = "black",             # Border color
    linewidth = 0.2
  ) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black", face = "bold", size = 12),
    axis.title.x = element_text(color = "black", face = "bold", size = 14),
    axis.title.y = element_text(color = "black", face = "bold", size = 14),
    strip.text = element_text(color = "black", face = "bold", size = 13),
    legend.text = element_text(color = "black", face = "bold.italic", size = 12),
    legend.title = element_text(color = "black", face = "bold", size = 13)
  ) +
  labs(fill = "Class") +
  guides(fill = guide_legend(ncol = 1))  # Legend in one column

# ------------------------------
# 10. Print barplot
# ------------------------------
print(bar_class)

# ------------------------------
# 11. Save figure
# ------------------------------
ggsave(
  filename = "Class_Relative_Abundance_Top30.png",
  plot = bar_class,
  width = 12,          # in inches
  height = 9,
  dpi = 600
)
#######################################################################
# End of Script
#######################################################################


