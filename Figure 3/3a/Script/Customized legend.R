# ==================================================
# Custom LEfSe legend with group-based colours
# ==================================================

library(dplyr)
library(ggplot2)

# --------------------------------------------------
# 1. Group colours (must match cladogram exactly)
# --------------------------------------------------
group_colors <- c(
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
  "C_R", "C_V",
  "N_J", "N_R", "N_V",
  "O_J", "O_R", "O_V"
)

# --------------------------------------------------
# 2. Read and clean LEfSe labels
# --------------------------------------------------
lefse_legend <- read.csv(
  "Figure 3/3a/Raw file/cladolabels.csv",
  stringsAsFactors = FALSE
) %>%
  mutate(
    Group = trimws(Group),   # <<< CRITICAL FIX
    Taxon = trimws(Taxon)
  ) %>%
  filter(Group %in% group_order) %>%
  mutate(
    Group = factor(Group, levels = group_order)
  ) %>%
  arrange(Group, Taxon) %>%
  mutate(
    Taxon = factor(Taxon, levels = unique(Taxon))
  )

# --------------------------------------------------
# 3. Assign colours per taxon (from its group)
# --------------------------------------------------
taxon_colors <- lefse_legend %>%
  distinct(Taxon, Group) %>%
  mutate(colour = group_colors[as.character(Group)]) %>%
  { setNames(.$colour, .$Taxon) }

# --------------------------------------------------
# 4. Legend-only plot (two columns, vertical order)
# --------------------------------------------------
p_legend <- ggplot(
  lefse_legend,
  aes(x = 1, y = Taxon, fill = Taxon)
) +
  geom_point(
    shape  = 22,     # square
    size   = 4,
    colour = "black"
  ) +
  
  scale_fill_manual(
    values = taxon_colors,
    breaks = levels(lefse_legend$Taxon),
    drop   = FALSE,
    name   = "LEfSe biomarkers"
  ) +
  
  theme_void() +
  theme(
    legend.position = "right",
    legend.title    = element_text(size = 11, face = "bold"),
    legend.text     = element_text(size = 9),
    
    legend.key.size  = unit(0.45, "cm"),
    legend.spacing.x = unit(0.15, "cm"),
    legend.spacing.y = unit(0.15, "cm"),
    
    plot.margin = margin(10, 10, 10, 10)
  ) +
  
  guides(
    fill = guide_legend(
      ncol = 2,
      byrow = FALSE,          # vertical stacking
      label.position = "right",
      keywidth  = unit(0.45, "cm"),
      keyheight = unit(0.45, "cm"),
      override.aes = list(
        shape = 22,
        size  = 5
      )
    )
  )

# --------------------------------------------------
# 5. Save
# --------------------------------------------------
ggsave(
  filename = "Figures/3a_LEfSe_custom_legend_grouped.png",
  plot     = p_legend,
  width    = 30,
  height   = 28,
  units    = "cm",
  dpi      = 600,
  bg       = "white"
)

##To generate the group legend 
library(ggplot2)
library(dplyr)

# --------------------------------------------------
# 1. Define groups and colours (EXACT cladogram colours)
# --------------------------------------------------
group_colors <- c(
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
  "C_R", "C_V",
  "N_J", "N_R", "N_V",
  "O_J", "O_R", "O_V"
)

# --------------------------------------------------
# 2. Dummy data ONLY to generate legend
# --------------------------------------------------
legend_df <- data.frame(
  Group = factor(group_order, levels = group_order),
  x = 1,
  y = seq_along(group_order)
)

# --------------------------------------------------
# 3. Legend-only plot
# --------------------------------------------------
p_group_legend <- ggplot(
  legend_df,
  aes(
    x = x,
    y = Group,
    fill = Group
  )
) +
  geom_point(
    shape  = 22,        # square
    size   = 4,
    colour = "black"
  ) +
  
  scale_fill_manual(
    values = group_colors,
    name   = "Groups"
  ) +
  
  theme_void() +
  theme(
    legend.position = "right",
    
    legend.title    = element_text(size = 10, face = "bold"),
    legend.text     = element_text(size = 9),
    
    legend.key.size = unit(0.45, "cm"),
    legend.spacing.y = unit(0.15, "cm"),
    
    plot.margin = margin(5, 5, 5, 5)
  ) +
  
  guides(
    fill = guide_legend(
      ncol = 1,                 # single compact column
      byrow = TRUE,
      label.position = "right", # box first → label
      keywidth  = unit(0.45, "cm"),
      keyheight = unit(0.45, "cm"),
      override.aes = list(
        shape = 22,
        size  = 5
      )
    )
  )

print(p_group_legend)

# --------------------------------------------------
# 4. Save
# --------------------------------------------------
ggsave(
  "Figures/3a_Group_colour_legend.png",
  p_group_legend,
  width  = 6,
  height = 8,
  units  = "cm",
  dpi    = 600,
  bg     = "white"
)
