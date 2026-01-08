
# ============================================================
# PICRUSt2 Nitrogen Metabolism Gene Analysis and Visualization
# ============================================================
# Author: Anita Singh
# Description:
# This script processes PICRUSt-predicted nitrogen metabolism
# gene counts, summarizes replicate data (mean ± SE),
# visualizes gene abundances across soil × treatment groups,
# and performs non-parametric statistical testing
# (Kruskal–Wallis + Dunn’s post hoc test).
#
# Experimental design:
# - 3 soil types: C (Conventional), O (Organic), N (Natural)
# - 3 treatments: R (RDF), V (Vermicompost), J (Jeevamrit)
# - 4 biological replicates per treatment
#
# Output:
# - Grouped bar plot
# - CSV files with full and significant Dunn test results
# ============================================================


# ----------------------------
# 1. Load required libraries
# ----------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(RColorBrewer)
library(readr)
library(FSA)     # For Dunn’s post hoc test


# ----------------------------
# 2. Read PICRUSt gene table
# ----------------------------
# Input file format:
# - Rows: genes
# - Columns: samples (e.g., C_R_1, O_V_3, etc.)
# - Values: predicted gene counts

gene_table <- read_csv("/home/student7/Documents/AnitaSingh/nitrogen.csv")


# ----------------------------
# 3. Create metadata from sample names
# ----------------------------
# Sample naming convention assumed:
# Soil_Treatment_Replicate (e.g., C_R_1)

samples <- colnames(gene_table)[-1]  # exclude "Gene" column

metadata <- data.frame(
  sample_id = samples,
  soil = substr(samples, 1, 1),       # C, O, N
  treatment = substr(samples, 3, 3),  # R, V, J
  replicate = substr(samples, 5, 5)   # 1–4
)

# Convert to factors with fixed order
metadata$soil <- factor(metadata$soil, levels = c("C", "O", "N"))
metadata$treatment <- factor(metadata$treatment, levels = c("R", "V", "J"))


# ----------------------------
# 4. Convert gene table to long format
# ----------------------------
# This format is required for ggplot2 and statistical tests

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
# Mapping of functional genes to nitrogen cycling processes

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
# IMPORTANT:
# - Mean is calculated across 4 biological replicates
# - Values are NOT summed

summary_df <- gene_long %>%
  group_by(Pathway, Gene, soil, treatment) %>%
  summarise(
    mean_count = mean(gene_count, na.rm = TRUE),
    se = sd(gene_count, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(Group = paste(soil, treatment, sep = "_"))


# ----------------------------
# 7. Fix plotting order (CRITICAL)
# ----------------------------

# Gene order within pathways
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

# Pathway order based on biogeochemical logic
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
# 8. Define color palette
# ----------------------------
group_levels <- unique(summary_df$Group)
palette_set3 <- brewer.pal(n = length(group_levels), name = "Set3")
names(palette_set3) <- group_levels


# ----------------------------
# 9. Create publication-ready plot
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
    text = element_text(color = "black", face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.title = element_text(size = 12),
    strip.text = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.title = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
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


# ============================================================
# STATISTICAL ANALYSIS
# ============================================================

# ----------------------------
# 11. Prepare grouping variable
# ----------------------------
gene_long <- gene_long %>%
  mutate(Group = paste(soil, treatment, sep = "_"))


# ----------------------------
# 12. Kruskal–Wallis test
# ----------------------------
# Tests whether gene abundances differ among groups

kw_results <- gene_long %>%
  group_by(Pathway, Gene) %>%
  summarise(
    kw_pvalue = kruskal.test(gene_count ~ Group)$p.value,
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(kw_pvalue, method = "BH"))

# Significant genes (BH-adjusted p < 0.05)
kw_results %>%
  filter(p_adj < 0.05)


# ----------------------------
# 13. Dunn’s post hoc test
# ----------------------------
# Identifies which groups differ when Kruskal–Wallis is significant

dunn_results <- gene_long %>%
  group_by(Pathway, Gene) %>%
  do(
    dunnTest(gene_count ~ Group, data = ., method = "bh")$res
  )

dunn_sig <- dunn_results %>%
  filter(P.adj < 0.05)


# ----------------------------
# 14. Save statistical results
# ----------------------------

# All pairwise comparisons
write_csv(
  dunn_results,
  "Dunn_test_results_all_comparisons.csv"
)

# Only significant comparisons
write_csv(
  dunn_sig,
  "Dunn_test_results_significant_only.csv"
)












# ============================================================
# Log scale predicted gene count
# PICRUSt Nitrogen Metabolism Gene Counts
# Kruskal–Wallis + Dunn Letters
# FINAL CLEAN SCRIPT (FIXED BIOLOGICAL PATHWAY ORDER)
# ============================================================

# ----------------------------
# 1. Load required libraries
# ----------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(RColorBrewer)
library(readr)
library(FSA)
library(rcompanion)

# ----------------------------
# 2. Read PICRUSt gene table
# ----------------------------
gene_table <- read_csv(
  "/home/student7/Documents/AnitaSingh/nitrogen.csv"
)

# ----------------------------
# 3. Create metadata from sample names
# ----------------------------
samples <- colnames(gene_table)[-1]

metadata <- data.frame(
  sample_id = samples,
  soil = substr(samples, 1, 1),
  treatment = substr(samples, 3, 3),
  replicate = substr(samples, 5, 5)
)

metadata$soil <- factor(metadata$soil, levels = c("C", "O", "N"))
metadata$treatment <- factor(metadata$treatment, levels = c("R", "V", "J"))

# ----------------------------
# 4. Long format gene table
# ----------------------------
gene_long <- gene_table %>%
  pivot_longer(
    cols = -Gene,
    names_to = "sample_id",
    values_to = "gene_count"
  ) %>%
  left_join(metadata, by = "sample_id") %>%
  mutate(Group = paste(soil, treatment, sep = "_"))

# ----------------------------
# 5. Assign nitrogen pathways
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
# 6. Summarise replicates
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
# 7. FIX GENE & PATHWAY ORDER (BIOLOGICAL ORDER LOCKED)
# ----------------------------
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
# 8. Dunn post-hoc test
# ----------------------------
dunn_results <- gene_long %>%
  group_by(Pathway, Gene) %>%
  do(dunnTest(gene_count ~ Group, data = ., method = "bh")$res)

# ----------------------------
# 9. Compact letter display
# ----------------------------
letter_df <- dunn_results %>%
  mutate(Comparison = gsub(" - ", "-", Comparison)) %>%
  group_by(Pathway, Gene) %>%
  do(
    cldList(P.adj ~ Comparison, data = ., threshold = 0.05)
  ) %>%
  ungroup() %>%
  rename(Group = Group, Letters = Letter)

# ----------------------------
# 10. Merge letters
# ----------------------------
summary_df <- summary_df %>%
  left_join(letter_df, by = c("Pathway", "Gene", "Group"))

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
# 11. BAR-WISE LETTER POSITIONING
# ----------------------------
summary_df <- summary_df %>%
  mutate(
    label_y = mean_count + se + (0.06 * mean_count)
  )

# ----------------------------
# 12. Color palette
# ----------------------------
group_levels <- unique(summary_df$Group)
palette_set3 <- brewer.pal(length(group_levels), "Set3")
names(palette_set3) <- group_levels

# ----------------------------
# 13. Final plot
# ----------------------------
p <- ggplot(summary_df, aes(x = Gene, y = mean_count, fill = Group)) +
  geom_col(position = position_dodge(width = 0.8)) +
  geom_errorbar(
    aes(ymin = mean_count - se, ymax = mean_count + se),
    width = 0.2,
    position = position_dodge(width = 0.8)
  ) +
  geom_text(
    aes(y = label_y, label = Letters),
    position = position_dodge(width = 0.8),
    size = 2.6,
    fontface = "bold",
    na.rm = TRUE
  ) +
  facet_grid(~ Pathway, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = palette_set3) +
  scale_y_log10(expand = expansion(mult = c(0, 0.35))) +
  labs(
    x = "Gene related to nitrogen metabolism",
    y = "Predicted gene count (log10 scale)"
  ) +
  theme_bw() +
  theme(
    text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "white", color = "black"),
    panel.border = element_rect(color = "black"),
    legend.title = element_blank(),
    panel.spacing = unit(1, "lines")
  )

print(p)

# ----------------------------
# 14. Save figure
# ----------------------------
ggsave(
  "PICRUSt_Nitrogen_Gene_Counts_Dunn_Letters_Clean.png",
  plot = p,
  width = 20,
  height = 10,
  dpi = 600
)




# ----------------------------
# 13. Final plot (LINEAR SCALE)
# ----------------------------
p <- ggplot(summary_df, aes(x = Gene, y = mean_count, fill = Group)) +
  geom_col(position = position_dodge(width = 0.8)) +
  geom_errorbar(
    aes(ymin = mean_count - se, ymax = mean_count + se),
    width = 0.2,
    position = position_dodge(width = 0.8)
  ) +
  geom_text(
    aes(y = label_y, label = Letters),
    position = position_dodge(width = 0.8),
    size = 2.6,
    fontface = "bold",
    na.rm = TRUE
  ) +
  facet_grid(~ Pathway, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = palette_set3) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.25))
  ) +
  labs(
    x = "Gene related to nitrogen metabolism",
    y = "Predicted gene count"
  ) +
  theme_bw() +
  theme(
    text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "white", color = "black"),
    panel.border = element_rect(color = "black"),
    legend.title = element_blank(),
    panel.spacing = unit(1, "lines")
  )

print(p)
