#######################################################################
# Pretreatment samples
# Taxonomic bar plot at Genera level (Top 40)
#######################################################################

rm(list = ls())  # Clear environment

# ------------------------------
# 1. Load required libraries
# ------------------------------
library(dplyr)
library(ggplot2)

# ------------------------------
# 2. Read input files
# ------------------------------
asv <- read.csv(
  "Supplementary figures/Figure S3/Raw file/Pretreatment_OTU.csv",
  row.names = 1,
  check.names = FALSE
)

meta <- read.csv(
  "Supplementary figures/Figure S3/Raw file/Pretreatment_metadata.csv",
  row.names = 1,
  check.names = FALSE
)

tax <- read.csv(
  "/Supplementary figures/Figure S3/Raw file/Pretreatment_Taxonomy.csv",
  row.names = 1,
  check.names = FALSE
)

# ------------------------------
# 3. Sanity checks
# ------------------------------
cat("ASV table:", dim(asv), "\n")
cat("Metadata:", dim(meta), "\n")
cat("Taxonomy:", dim(tax), "\n")

# Check sample consistency
stopifnot(all(colnames(asv) %in% rownames(meta)))
stopifnot(all(rownames(meta) %in% colnames(asv)))

# Check taxa consistency
stopifnot(all(rownames(asv) %in% rownames(tax)))
stopifnot(all(rownames(tax) %in% rownames(asv)))

# ------------------------------
# 4. Create microeco microtable
# ------------------------------
mt <- microtable$new(
  otu_table    = asv,
  tax_table    = tax,
  sample_table = meta
)

# Clean and calculate relative abundance
mt$tidy_dataset()
mt$cal_abund()

# ------------------------------
# 5. Transform to Genera level (Top 40)
# ------------------------------
t_genus <- trans_abund$new(
  dataset = mt,
  taxrank = "Genus",
  ntaxa   = 40
)

# ------------------------------
# 6. Generate bar plot
# ------------------------------
bar_genus <- t_genus$plot_bar(
  others_color = "grey70",
  xtext_keep   = TRUE,
  barwidth     = 0.9
)

# ------------------------------
# 7. Styling: all black text, bold ticks
# ------------------------------
bar_genus <- bar_genus +
  geom_bar(
    stat = "identity",
    position = "stack",
    color = "black",
    linewidth = 0.25
  ) +
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    
    axis.text.x = element_text(
      color = "black",
      face  = "bold",
      size  = 12,
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_text(
      color = "black",
      face  = "bold",
      size  = 12
    ),
    
    axis.title.x = element_text(
      color = "black",
      face  = "bold",
      size  = 14
    ),
    axis.title.y = element_text(
      color = "black",
      face  = "bold",
      size  = 14
    ),
    
    legend.text = element_text(
      color = "black",
      face  = "bold",
      size  = 11
    ),
    legend.title = element_text(
      color = "black",
      face  = "bold",
      size  = 12
    )
  ) +
  labs(
    x = "Pretreatment Samples",
    y = "Relative Abundance (%)",
    fill = "Genus"
  )

# ------------------------------
# 8. Print plot
# ------------------------------
print(bar_genus)

# ------------------------------
# 9. Save figure
# ------------------------------
ggsave(
  filename = "Figures/S3_Pretreatment_top40genera_barplot.png",
  plot     = bar_genus,
  width    = 15,
  height   = 8,
  dpi      = 600
)

#######################################################################
# End of script
#######################################################################
