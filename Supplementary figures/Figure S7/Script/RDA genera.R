
library(tidyverse)
library(RColorBrewer)

# Read data
df <- read.csv("Supplementary figures/Figure S7/Raw file/RDA genera.csv", check.names = FALSE)

# Pivot longer
df_long <- df %>%
  pivot_longer(
    cols = -c(Genus, Class),
    names_to = "Sample",
    values_to = "RelAbundance"
  ) %>%
  mutate(
    Group = sub("_[0-9]+$", "", Sample)
  )

# Average replicates within each group
df_mean <- df_long %>%
  group_by(Group, Genus, Class) %>%
  summarise(
    MeanRelAbundance = mean(RelAbundance),
    .groups = "drop"
  ) %>%
  mutate(
    Genus_Class = paste0(Genus, " – ", Class)
  )

# Order genera by overall mean abundance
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
    Genus_Class = factor(Genus_Class, levels = genus_order)
  )

# Number of taxa
n_taxa <- length(genus_order)

# Interpolated Set3 palette
palette_colors <- colorRampPalette(
  brewer.pal(12, "Set3")
)(n_taxa)

# Create plot
p <- ggplot(df_mean, aes(x = Group, y = MeanRelAbundance, fill = Genus_Class)) +
  geom_bar(
    stat = "identity",
    width = 0.8,
    color = "black",
    linewidth = 0.2
  ) +
  scale_fill_manual(values = palette_colors) +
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
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      face = "bold",
      color = "black"
    ),
    axis.text.y = element_text(
      face = "bold",
      color = "black"
    ),
    axis.title = element_text(
      face = "bold",
      color = "black"
    ),
    legend.title = element_text(
      face = "bold",
      color = "black"
    ),
    legend.text = element_text(
      face = "italic",
      color = "black",
      size = 9
    )
  )

# Save plot
ggsave(
  filename = "Figures/S7_Genus_mean_relative_abundance.png",
  plot = p,
  width = 8,
  height = 6,
  dpi = 300
)
