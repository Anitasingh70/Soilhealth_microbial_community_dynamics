
# ============================================================
# PICRUSt2 Nitrogen Cycling Gene Analysis
# ============================================================
# Author: Anita Singh
# ============================================================
# This script analyzes PICRUSt2-predicted nitrogen metabolism
# genes across soil type × treatment combinations.
# Gene abundances are summarized across replicates, tested
# using Kruskal–Wallis and Dunn’s post hoc tests, and visualized
# as log10 fold changes relative to the C_R control.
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
library(scales)

# ----------------------------
# 2. Read PICRUSt gene table
# ----------------------------
gene_table <- read_csv(
  "/home/student7/Documents/AnitaSingh/nitrogen.csv",
  show_col_types = FALSE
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
# 4. Long-format gene table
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

# ============================================================
# STATISTICAL ANALYSIS
# ============================================================

# ----------------------------
# 6. Kruskal–Wallis test (overall effect)
# ----------------------------
kw_results <- gene_long %>%
  group_by(Pathway, Gene) %>%
  summarise(
    kw_pvalue = kruskal.test(gene_count ~ Group)$p.value,
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(kw_pvalue, method = "BH"))

# Save KW results
write_csv(
  kw_results,
  "KruskalWallis_results_BH_adjusted.csv"
)

# ----------------------------
# 7. Dunn’s post hoc test
# ----------------------------
dunn_results <- gene_long %>%
  group_by(Pathway, Gene) %>%
  do(dunnTest(gene_count ~ Group, data = ., method = "bh")$res)

dunn_sig <- dunn_results %>%
  filter(P.adj < 0.05)

# Save Dunn test results
write_csv(
  dunn_results,
  "Dunn_test_results_all_comparisons.csv"
)

write_csv(
  dunn_sig,
  "Dunn_test_results_significant_only.csv"
)

# ----------------------------
# 8. Compact letter display (for plotting)
# ----------------------------
letter_df <- dunn_results %>%
  mutate(Comparison = gsub(" - ", "-", Comparison)) %>%
  group_by(Pathway, Gene) %>%
  do(cldList(P.adj ~ Comparison, data = ., threshold = 0.05)) %>%
  ungroup() %>%
  rename(Letters = Letter)

# ============================================================
# SUMMARY & FOLD CHANGE CALCULATION
# ============================================================

# ----------------------------
# 9. Summary statistics (RAW COUNTS)
# ----------------------------
summary_df <- gene_long %>%
  group_by(Pathway, Gene, Group) %>%
  summarise(
    mean_count = mean(gene_count, na.rm = TRUE),
    se = sd(gene_count, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# ----------------------------
# 10. Fold change vs C_R (with pseudocount)
# ----------------------------
pseudo <- 1e-6

summary_df <- summary_df %>%
  group_by(Pathway, Gene) %>%
  mutate(
    CR_mean = mean_count[Group == "C_R"],
    CR_mean = ifelse(is.na(CR_mean) | CR_mean == 0, pseudo, CR_mean),
    fold_change = mean_count / CR_mean,
    log10_FC = log10(fold_change)
  ) %>%
  ungroup()

# ----------------------------
# 11. Log-scale error bars
# ----------------------------
summary_df <- summary_df %>%
  mutate(
    se_FC = se / CR_mean,
    ymin = log10(pmax(fold_change - se_FC, pseudo)),
    ymax = log10(fold_change + se_FC)
  )

# ----------------------------
# 12. Merge letters & label position
# ----------------------------
summary_df <- summary_df %>%
  left_join(letter_df, by = c("Pathway", "Gene", "Group")) %>%
  mutate(
    label_y = ifelse(
      log10_FC >= 0,
      ymax + 0.05,   # above positive bars
      ymin - 0.05    # below negative bars
    )
  )

# ----------------------------
# 13. Biological factor order
# ----------------------------
summary_df <- summary_df %>%
  mutate(
    Pathway = factor(
      Pathway,
      levels = c(
        "Dissimilatory nitrate reduction",
        "Assimilatory nitrate reduction",
        "Denitrification",
        "Nitrogen fixation",
        "Nitrification"
      )
    ),
    Gene = factor(
      Gene,
      levels = c(
        "nirB/D", "nrfA/H",
        "narB", "nirA",
        "nirK", "norB/C", "nosZ",
        "nifD/K/H",
        "amoA", "hao"
      )
    )
  )

# ----------------------------
# 14. Colors 
# ----------------------------
group_colors <- c(
  "C_J" = "#1f78b4",  # blue
  "C_R" = "#1b9e77",
  "C_V" = "#d95f02",
 
  "N_J" = "#a6761d",
  "N_R" = "#e6ab02",
  "N_V" = "#666666",
  
  "O_J" = "#e7298a",
  "O_R" = "#7570b3",
  "O_V" = "#66a61e"
)

group_order <- c(
  "C_J", "C_R", "C_V",
  "N_J", "N_R", "N_V",
  "O_J", "O_R", "O_V"
)

summary_df$Group <- factor(summary_df$Group, levels = group_order)

# ============================================================
# FINAL PLOT
# ============================================================
p <- ggplot(summary_df, aes(x = Gene, y = log10_FC, fill = Group)) +
  
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  
  geom_errorbar(
    aes(ymin = ymin, ymax = ymax),
    position = position_dodge(width = 0.8),
    width = 0.25
  ) +
  
  geom_hline(yintercept = 0, linetype = "dashed") +
  
  geom_text(
    aes(y = label_y, label = Letters),
    position = position_dodge(width = 0.8),
    size = 2.6,
    fontface = "bold",
    na.rm = TRUE
  ) +
  
  facet_grid(
    ~ Pathway,
    scales = "free_x",
    space = "free_x",
    drop = FALSE
  ) +
  scale_y_continuous(
    limits = c(-1.4, 0.5),
    breaks = c(
      -1.4, -1.2, -1.0, -0.75, -0.5, -0.25, 0, 0.25, 0.5
    ),
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  coord_cartesian(ylim = c(-1.4, 0.5)) +
  scale_fill_manual(
    values = group_colors,
    limits = group_order,
    name = "Group"
  ) +
  labs(
    x = "Gene related to nitrogen metabolism",
    y = expression(Log[10]~"fold change relative to C_R")
  ) +
  
  theme_bw() +
  theme(
    axis.text.x = element_text(
      color = "black",
      face = "bold",
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_text(
      color = "black",
      face = "bold"
    ),
    
    axis.title.x = element_text(
      color = "black",
      face = "plain"
    ),
    axis.title.y = element_text(
      color = "black",
      face = "plain"
    ),
    
    legend.title = element_text(
      color = "black",
      face = "bold"
    ),
    legend.text = element_text(
      color = "black",
      face = "bold"
    ),
    
    strip.text = element_text(
      color = "black",
      face = "bold"
    ),
    
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black")
  )

print(p)

# ----------------------------
# 15. Save figure
# ----------------------------
ggsave(
  "PICRUSt_Log10_FoldChange_vs_CR3_Nitrogen_Genes.png",
  plot = p,
  width = 20,
  height = 10,
  dpi = 600
)
