library(tidyverse)
library(RColorBrewer)

# ============================================================
# Read data
# ============================================================

df <- read.csv(
  "Supplementary figures/Figure S7/Raw file/RDA genera.csv",
  check.names = FALSE
)

# ============================================================
# Convert to long format
# ============================================================

df_long <- df %>%
  pivot_longer(
    cols = -c(Genus, Class),
    names_to = "Sample",
    values_to = "RelAbundance"
  ) %>%
  mutate(
    Group = sub("_[0-9]+$", "", Sample)
  )

# ============================================================
# Average replicates within each group
# ============================================================

df_mean <- df_long %>%
  group_by(Group, Genus, Class) %>%
  summarise(
    MeanRelAbundance = mean(RelAbundance),
    .groups = "drop"
  ) %>%
  mutate(
    Genus_Class = paste0(Genus, " – ", Class)
  )

# ============================================================
# Order genera by overall mean abundance
# ============================================================

genus_order <- df_mean %>%
  group_by(Genus_Class) %>%
  summarise(
    OverallMean = mean(MeanRelAbundance),
    .groups = "drop"
  ) %>%
  arrange(desc(OverallMean)) %>%
  pull(Genus_Class)

df_mean <- df_mean %>%
  mutate(
    Genus_Class = factor(
      Genus_Class,
      levels = genus_order
    )
  )

# ============================================================
# Generate color palette
# ============================================================

n_taxa <- length(genus_order)

palette_colors <- colorRampPalette(
  brewer.pal(12, "Set3")
)(n_taxa)

# ============================================================
# Create stacked barplot
# ============================================================

p <- ggplot(
  df_mean,
  aes(
    x = Group,
    y = MeanRelAbundance,
    fill = Genus_Class
  )
) +
  
  geom_bar(
    stat = "identity",
    width = 0.8,
    color = "black",
    linewidth = 0.2
  ) +
  
  scale_fill_manual(
    values = palette_colors
  ) +
  
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1)
  ) +
  
  labs(
    x = "Group",
    y = "Mean relative abundance (%)",
    fill = "Genus – Class"
  ) +
  
  theme_bw() +
  
  theme(
    
    # X-axis labels
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      face = "bold",
      color = "black",
      size = 12
    ),
    
    # Y-axis labels
    axis.text.y = element_text(
      face = "bold",
      color = "black",
      size = 12
    ),
    
    # Axis titles
    axis.title = element_text(
      face = "bold",
      color = "black",
      size = 14
    ),
    
    # Legend title
    legend.title = element_text(
      face = "bold",
      color = "black",
      size = 16
    ),
    
    # Legend text
    legend.text = element_text(
      face = "bold",
      color = "black",
      size = 12
    )
  )

# ============================================================
# Display plot
# ============================================================

print(p)

# ============================================================
# Save high-resolution figure
# ============================================================

ggsave(
  filename = "Figures/S7_Genus_mean_relative_abundance.png",
  plot = p,
  width = 10,
  height = 8,
  dpi = 600,
  bg = "white"
)
