# ============================================================
# LEfSe-significant genera:
# Fold-change bubble plots across experimental groups
# ============================================================

# -----------------------------
# Load required packages
# -----------------------------
library(tidyverse)

# -----------------------------
# 1. Load input data
# -----------------------------
lefse_genus <- read.csv(
  "Figure 3/3b/Raw file/LEfSe_Genus_Results.csv",
  stringsAsFactors = FALSE
)

asv_abund <- read.csv(
  "Figure 3/3b/Raw file/lefsegenera_otu.csv",
  stringsAsFactors = FALSE
)

# -----------------------------
# 2. Convert abundance table to long format
# -----------------------------
asv_long <- asv_abund %>%
  pivot_longer(
    cols = -Genus,
    names_to = "Sample",
    values_to = "Abundance"
  ) %>%
  mutate(
    Group = sub("(_[0-9]+)$", "", Sample)
  )

# -----------------------------
# 3. Retain only LEfSe-significant genera
# -----------------------------
sig_genera <- unique(lefse_genus$Genus)

asv_sig_long <- asv_long %>%
  filter(Genus %in% sig_genera)

# -----------------------------
# 4. Fold-change calculation for all reference groups
# -----------------------------
all_fc_data <- list()
groups <- unique(lefse_genus$Group)

for (g in groups) {

  genera_g <- lefse_genus %>%
    filter(Group == g) %>%
    pull(Genus)

  if (length(genera_g) > 0) {

    mean_abund <- asv_sig_long %>%
      filter(Genus %in% genera_g) %>%
      group_by(Genus, Group) %>%
      summarise(mean_abund = mean(Abundance), .groups = "drop")

    fc_data <- mean_abund %>%
      group_by(Genus) %>%
      mutate(ref_mean = mean_abund[Group == g]) %>%
      ungroup() %>%
      mutate(
        fold_change = ifelse(ref_mean > 0, mean_abund / ref_mean, NA),
        RefGroup = g
      )

    all_fc_data[[g]] <- fc_data
  }
}

all_fc_data <- bind_rows(all_fc_data)

# -----------------------------
# 5. Set group order (ensures empty facets appear)
# -----------------------------
all_groups <- c(
  "C_J", "C_R", "C_V",
  "N_J", "N_R", "N_V",
  "O_J", "O_R", "O_V"
)

all_fc_data <- all_fc_data %>%
  mutate(
    RefGroup = factor(RefGroup, levels = all_groups),
    Group    = factor(Group, levels = all_groups)
  )

# -----------------------------
# 6. Bubble plot: fold-change across groups
# -----------------------------
p <- ggplot(
  all_fc_data,
  aes(x = Group, y = Genus, size = fold_change, color = fold_change)
) +
  geom_point(alpha = 0.7) +
  scale_size_continuous(range = c(0.5, 4)) +
  scale_color_viridis_c(option = "plasma") +
  theme_bw() +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, face = "bold", colour = "black"),
    axis.text.y  = element_text(face = "bold", colour = "black", size = 11),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    strip.text   = element_text(face = "bold", size = 13)
  ) +
  labs(
    x = "Group",
    y = "Genus",
    size = "Fold-change",
    color = "Fold-change"
  ) +
  facet_wrap(~RefGroup, scales = "free_y", drop = FALSE)

print(p)

# -----------------------------
# 7. Save figure
# -----------------------------
ggsave(
  filename = "Figures/3b_lefse_foldchange_bubbleplot.png",
  plot = p,
  width = 25,
  height = 15,
  dpi = 600
)

