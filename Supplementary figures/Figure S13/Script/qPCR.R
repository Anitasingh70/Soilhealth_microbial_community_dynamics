# ============================================================
# qPCR Nitrogen Cycling Gene Plot (Gene-wise, Log Scale)
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(RColorBrewer)
library(scales)

# ----------------------------
# 1. Read qPCR data
# ----------------------------
qPCRdata <- read_csv(
  "Supplementary figures/Figure S13/Raw file/qPCR results.csv",
  show_col_types = FALSE
)

# ----------------------------
# 2. Create Group (9 combinations)
# ----------------------------
qPCRdata <- qPCRdata %>%
  mutate(
    Soil = factor(`Soil type`, levels = c("C", "O", "N")),
    Treatment = factor(Treatment, levels = c("R", "V", "J")),
    Group = paste(Soil, Treatment, sep = "_")
  )

# ----------------------------
# 3. Select & rename genes (IMPORTANT)
# ----------------------------
gene_df <- qPCRdata %>%
  dplyr::select(
    Group,
    nirK = `nirK (copies g soil -1)`,
    nifH = `nifH (copies g soil -1)`,
    nrfA = `nrfA (copies g soil -1)`
  )

# ----------------------------
# 4. Long format
# ----------------------------
gene_long <- gene_df %>%
  pivot_longer(
    cols = -Group,
    names_to = "Gene",
    values_to = "Copies"
  )

gene_long$Gene <- factor(
  gene_long$Gene,
  levels = c("nirK", "nifH", "nrfA")
)

# ----------------------------
# 5. Summary statistics (mean ± SE)
# ----------------------------
summary_qpcr <- gene_long %>%
  group_by(Gene, Group) %>%
  summarise(
    mean = mean(Copies, na.rm = TRUE),
    se = sd(Copies, na.rm = TRUE) / sqrt(sum(!is.na(Copies))),
    .groups = "drop"
  )

# ----------------------------
# Consistent group colors
# ----------------------------
group_colors <- c(
  "C_J" = "#1f78b4",   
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

summary_qpcr$Group <- factor(summary_qpcr$Group, levels = group_order)

# ----------------------------
# 6. Gene-wise clustered bar plot (LOG SCALE)
# ----------------------------
p_qpcr <- ggplot(summary_qpcr, aes(x = Gene, y = mean, fill = Group)) +
  
  geom_col(
    position = position_dodge(width = 0.85),
    width = 0.7
  ) +
  
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se),
    position = position_dodge(width = 0.85),
    width = 0.25
  ) +
  
  scale_y_log10(
    labels = scientific_format()
  ) +
  
  scale_fill_manual(
    values = group_colors,
    limits = group_order,
    name = "Group"
  ) +
  
  labs(
    x = "Nitrogen cycling gene",
    y = expression("Gene copies g"^{-1}~"soil (log"[10]*")")
  ) +
  
  theme_bw() +
  theme(
    text = element_text(face = "bold", color = "black"),
    
    axis.title.x = element_text(face = "plain", color = "black"),
    axis.text.x  = element_text(face = "bold", color = "black"),
    
    axis.title.y = element_text(face = "plain", color = "black"),
    axis.text.y  = element_text(face = "bold", color = "black"),
    
    legend.title = element_text(face = "bold", color = "black"),
    legend.text  = element_text(color = "black"),
    
    panel.grid = element_blank()
  )

print(p_qpcr)

ggsave(
  "qPCR_Nitrogen_Genes_LogScale_GroupColors.png",
  plot = p_qpcr,
  width = 8,
  height = 6,
  dpi = 600
)
