# ============================================================
# PICRUSt Nitrogen Metabolism Gene Plot
# End-to-end script (clean + publication ready)
# ============================================================

# ----------------------------
# 1. Load required libraries
# ----------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(RColorBrewer)
library(readr)

# ----------------------------
# 2. Read PICRUSt gene table
# ----------------------------
gene_table <- read_csv("/home/student7/Documents/AnitaSingh/nitrogen.csv")

# ----------------------------
# 3. Create metadata from sample names
# ----------------------------
samples <- colnames(gene_table)[-1]  # exclude Gene column

metadata <- data.frame(
  sample_id = samples,
  soil = substr(samples, 1, 1),       # C, O, N
  treatment = substr(samples, 3, 3),  # R, V, J
  replicate = substr(samples, 5, 5)   # 1–4
)

metadata$soil <- factor(metadata$soil, levels = c("C", "O", "N"))
metadata$treatment <- factor(metadata$treatment, levels = c("R", "V", "J"))

# ----------------------------
# 4. Convert gene table to long format
# ----------------------------
gene_long <- gene_table %>%
  pivot_longer(
    cols = -Gene,
    names_to = "sample_id",
    values_to = "gene_count"
  ) %>%
  left_join(metadata, by = "sample_id")

# ----------------------------
# 5. Assign genes to nitrogen pathways
# ----------------------------
gene_pathway <- data.frame(
  Gene = c(
    "nirB/D", "nrfA/H",
    "narB", "nirA",
    "nirK", "norB/C", "nosZ",
    "nifD/K/H",
    "amoA", "hao"
  ),
  Pathway = c(
    "Dissimilatory nitrate reduction",
    "Dissimilatory nitrate reduction",
    "Assimilatory nitrate reduction",
    "Assimilatory nitrate reduction",
    "Denitrification",
    "Denitrification",
    "Denitrification",
    "Nitrogen fixation",
    "Nitrification",
    "Nitrification"
  )
)

gene_long <- gene_long %>%
  left_join(gene_pathway, by = "Gene")

# ----------------------------
# 6. Summarise replicates (mean ± SE)
# ----------------------------
summary_df <- gene_long %>%
  group_by(Pathway, Gene, soil, treatment) %>%
  summarise(
    mean_count = mean(gene_count, na.rm = TRUE),
    se = sd(gene_count, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(Group = paste(soil, treatment, sep = "_"))

# ----------------------------
# 7. FIX ORDER (CRITICAL)
# ----------------------------

# Gene order
summary_df$Gene <- factor(
  summary_df$Gene,
  levels = c(
    "nirB/D", "nrfA/H",
    "narB", "nirA",
    "nirK", "norB/C", "nosZ",
    "nifD/K/H",
    "amoA", "hao"
  )
)

# Pathway order (BIOGEOCHEMICAL LOGIC — DO NOT CHANGE)
summary_df$Pathway <- factor(
  summary_df$Pathway,
  levels = c(
    "Dissimilatory nitrate reduction",
    "Assimilatory nitrate reduction",
    "Denitrification",
    "Nitrogen fixation",
    "Nitrification"
  )
)

# ----------------------------
# 8. Define subtle color palette (Set3)
# ----------------------------
group_levels <- unique(summary_df$Group)
palette_set3 <- brewer.pal(n = length(group_levels), name = "Set3")
names(palette_set3) <- group_levels

# ----------------------------
# 9. Final plot
# ----------------------------
p <- ggplot(summary_df,
            aes(x = Gene, y = mean_count, fill = Group)) +
  geom_col(position = position_dodge(width = 0.8)) +
  geom_errorbar(
    aes(ymin = mean_count - se, ymax = mean_count + se),
    width = 0.2,
    position = position_dodge(width = 0.8),
    colour = "black"
  ) +
  facet_grid(~ Pathway, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = palette_set3) +
  labs(
    x = "Gene related to nitrogen metabolism",
    y = "Predicted gene count"
  ) +
  theme_bw() +
  theme(
    # TEXT
    text = element_text(color = "black", face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(),
    axis.title = element_text(size = 12),
    strip.text = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.title = element_blank(),
    
    # REMOVE GRIDS
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    # PANEL
    strip.background = element_rect(fill = "white", color = "black"),
    panel.border = element_rect(color = "black"),
    panel.spacing = unit(1, "lines")
  )

print(p)

# ----------------------------
# 10. Save figure
# ----------------------------
ggsave(
  filename = "PICRUSt_Nitrogen_Gene_Counts.png",
  plot = p,
  width = 20,
  height = 10,
  dpi = 600
)
