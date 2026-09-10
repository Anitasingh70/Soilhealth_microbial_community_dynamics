# ============================================================
# Figure 1A: Boxplot of Tillers by Treatment and Soil Type
# (Revised according to comments)
# ============================================================

# Load required libraries
library(tidyverse)

# ------------------------------------------------------------
# Load dataset
# ------------------------------------------------------------
data <- read.csv("Figure 1/1a/Raw file/tillers.csv")

# ------------------------------------------------------------
# Recode factors
# ------------------------------------------------------------
data <- data %>%
  mutate(
    Treatment = factor(
      Treatment,
      levels = c("J", "R", "V")
    ),
    
    Soil.type = factor(
      Soil.type,
      levels = c("C", "N", "O"),
      labels = c("Conventional", "Natural", "Organic")
    )
  )

# ------------------------------------------------------------
# Create boxplot
# ------------------------------------------------------------
p_box <- ggplot(data,
                aes(x = Treatment,
                    y = No..of.tillers)) +
  
  # Grey boxplots
  geom_boxplot(
    fill = "grey85",
    colour = "black",
    outlier.shape = NA,
    width = 0.65
  ) +
  
  # Individual observations
  geom_jitter(
    width = 0.25,
    height = 0,
    size = 2.8,
    colour = "black",
    alpha = 0.9,
    seed = 123
  ) +
  
  # Facets by soil type
  facet_wrap(~Soil.type) +
  
  # Axis labels
  labs(
    x = "Treatment",
    y = "No. of tillers"
  ) +
  
  # Publication theme
  theme_minimal(base_size = 18) +
  
  theme(
    
    # Facet labels
    strip.text = element_text(
      face = "bold",
      size = 16,
      colour = "black"
    ),
    
    # Axis titles
    axis.title = element_text(
      face = "bold",
      size = 18,
      colour = "black"
    ),
    
    # Axis text
    axis.text.x = element_text(
      face = "bold",
      size = 15,
      colour = "black",
      angle = 0,
      hjust = 0.5
    ),
    
    axis.text.y = element_text(
      face = "bold",
      size = 15,
      colour = "black"
    ),
    
    # Panel border
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.8
    ),
    
    # Remove legend
    legend.position = "none"
  )

# ------------------------------------------------------------
# Display figure
# ------------------------------------------------------------
print(p_box)

# ------------------------------------------------------------
# Save figure
# ------------------------------------------------------------
ggsave(
  "Figures/1a_Boxplot_Tillers.png",
  plot = p_box,
  width = 15,
  height = 6,
  dpi = 600,
  bg = "white"
)
