############################################################
# Alpha Diversity Analysis using microeco
# This script calculates alpha diversity indices
############################################################

# ==========================================================
# 1. Load required libraries
# ==========================================================
library(dplyr)
library(readr)
library(microeco)
library(ggplot2)

# ==========================================================
# 2. Read input files
# ==========================================================
# ASV/OTU abundance table
# Rows = ASVs, Columns = Samples
asv <- read.csv(
  "Supplementary figures/Figure S5/Raw file/OTU.csv",
  row.names = 1,
  check.names = FALSE
)

# Sample metadata
# Rows = Samples, Columns = experimental variables
meta <- read.csv(
  "Supplementary figures/Figure S5/Raw file/metadata.csv",
  row.names = 1,
  check.names = FALSE
)

# Taxonomy table
# Rows = ASVs, Columns = taxonomic ranks
tax <- read.csv(
  "Supplementary figures/Figure S5/Raw file/Taxonomy.csv",
  row.names = 1,
  check.names = FALSE
)

# ==========================================================
# 3. Basic sanity checks
# ==========================================================
cat("ASV table dimensions:", dim(asv), "\n")
cat("Metadata dimensions:", dim(meta), "\n")
cat("Taxonomy dimensions:", dim(tax), "\n")

# Check if sample names match between ASV table and metadata
setdiff(colnames(asv), rownames(meta))   # should return character(0)
setdiff(rownames(meta), colnames(asv))   # should return character(0)

# Check if ASV IDs match between ASV table and taxonomy
setdiff(rownames(asv), rownames(tax))    # should return character(0)
setdiff(rownames(tax), rownames(asv))    # should return character(0)

# ==========================================================
# 4. Clean metadata column names
# ==========================================================
# Replace spaces with underscores (required by microeco)
colnames(meta) <- gsub(" ", "_", colnames(meta))
colnames(meta)
# Expected: Soiltype, Treatment, Replicate

# ==========================================================
# 5. Create microtable object
# ==========================================================
mt <- microtable$new(
  otu_table    = asv,
  tax_table    = tax,
  sample_table = meta
)

# ==========================================================
# 6. Calculate alpha diversity indices
# ==========================================================
# Calculate alpha diversity metrics
mt$cal_alphadiv()

# Inspect calculated alpha diversity table
head(mt$alpha_diversity)

# ==========================================================
# 7. Create trans_alpha object for plotting & statistics
# ==========================================================
t_alpha <- trans_alpha$new(dataset = mt)

# Inspect long-format alpha diversity data
head(t_alpha$data_alpha)

# Structure of t_alpha$data_alpha:
# Sample | Measure | Value | Soiltype | Treatment | Replicate

# ==========================================================
# 8. Export alpha diversity results
# ==========================================================
# Save full alpha diversity table
write.csv(
  mt$alpha_diversity,
  file = "alpha_diversity_indices.csv",
  row.names = TRUE
)

# ==========================================================
# 9. Calculate mean and standard error of alpha diversity 
# ==========================================================
alpha <- read.csv(
  "Tables/alpha_diversity_indices.csv",
  row.names = 1,
  check.names = FALSE
)
head(alpha)

alpha$Group_main <- sub("_[0-9]+$", "", alpha$Group)
head(alpha[, c("Group", "Group_main")])

se <- function(x) {
  sd(x, na.rm = TRUE) / sqrt(length(na.omit(x)))
}
library(dplyr)

alpha_summary <- alpha %>%
  group_by(Group_main) %>%
  summarise(
    across(
      c(Observed, Chao1, ACE, Shannon, Simpson, InvSimpson, Fisher, Pielou),
      list(
        mean = ~mean(.x, na.rm = TRUE),
        se   = ~sd(.x, na.rm = TRUE) / sqrt(n())
      ),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )
View(alpha_summary)

# ==========================================================
# 10. Export the alpha summary results
# ==========================================================
write.csv(
  alpha_summary,
  "Tables/alpha_diversity_mean_SE.csv",
  row.names = FALSE
)


# ============================================================
# Environment setup
# ============================================================
rm(list = ls())  # Clear environment

# --- Load required libraries ---
library(tidyverse)

# ============================================================
# Load dataset
# ============================================================
data <- read.csv("Supplementary figures/Figure S5/Processed data file/alpha_diversity_indices.csv")
head(data)

# ============================================================
# Recode factors (custom order for plotting)
# ============================================================
data <- data %>%
  mutate(
    Treatment = factor(Treatment, levels = c("J", "R", "V")),  # J, R, V order
    Soil.type = factor(Soil.type, levels = c("C", "N", "O"))   # C, N, O order
  )

# ============================================================
# Convert to long format for faceting
# ============================================================
alpha_long <- data %>%
  pivot_longer(
    cols = c(Observed.ASVs, Shannon.Index, Evenness.Index),
    names_to = "Metric",
    values_to = "Value"
  )

# Rename metrics for clean facet labels
alpha_long$Metric <- factor(
  alpha_long$Metric,
  levels = c("Observed.ASVs", "Shannon.Index", "Evenness.Index"),
  labels = c("Observed ASVs", "Shannon Index", "Evenness Index")
)

# ============================================================
# Create multi-panel boxplot
# ============================================================
p_box <- ggplot(alpha_long, aes(x = Treatment, y = Value)) +
  
  # Boxplot
  geom_boxplot(aes(fill = Soil.type),
               outlier.shape = NA,
               alpha = 0.6) +
  
  # Jittered points
  geom_jitter(
    aes(shape = Treatment),
    width = 0.2,
    height = 0,
    size = 2.3,
    alpha = 0.9,
    color = "black"
  ) +
  
  # Facet into 3 sub-figures
  facet_wrap(~Metric, scales = "free_y", nrow = 1) +
  
  # Soil type colors
  scale_fill_manual(
    name = "Soil Type",
    values = c("C" = "#F8766D", "N" = "#00BA38", "O" = "#619CFF"),
    labels = c("C - Conventional", "N - Natural", "O - Organic")
  ) +
  
  # Treatment shapes
  scale_shape_manual(
    name = "Treatment",
    values = c("J" = 16, "R" = 17, "V" = 15),
    labels = c("J - Jeevamrit", "R - 100% RDF", "V - Vermicompost")
  ) +
  
  # Labels
  labs(
    x = "Group",
    y = "Alpha diversity"
  ) +
  
  # Theme styling
  theme_minimal(base_size = 18) +
  theme(
    strip.text = element_text(face = "bold", size = 16),   # facet titles
    axis.text.x = element_text(face = "bold", angle = 45, hjust = 1),
    axis.text.y = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold", color = "black"),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    legend.position = "right"
  )

# ============================================================
# Display plot
# ============================================================
print(p_box)

# ============================================================
# Save figure (publication quality)
# ============================================================
ggsave(
  "Figures/S5_AlphaDiversity_Observed_Shannon_Evenness_Boxplot.png",
  p_box,
  width = 16,
  height = 6,
  dpi = 600
)
