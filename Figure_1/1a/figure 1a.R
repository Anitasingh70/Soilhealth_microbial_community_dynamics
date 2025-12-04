# ============================================================
#               Boxplot of Tillers by Treatment & Soil Type
# ============================================================
# Environment setup
rm(list = ls())  # Clear environment

# --- Load required libraries ---
library(tidyverse)

# ------------------------------------------------------------
# Load dataset
# ------------------------------------------------------------
data <- read.csv("/home/student7/Documents/AnitaSingh/edaphicmetadata.csv")

# ------------------------------------------------------------
# Recode factors (set custom order for plotting)
# ------------------------------------------------------------
data <- data %>%
  mutate(
    Treatment = factor(Treatment, levels = c("J", "R", "V")),     # J, R, V order
    Soil.type = factor(Soiltype, levels = c("C", "N", "O"))       # C, N, O order
  )

# ------------------------------------------------------------
# Create boxplot
# • Boxplot colored by Soil Type
# • Jittered points styled by Treatment
# • Faceted by Soil Type
# ------------------------------------------------------------
p_box <- ggplot(data, aes(x = Treatment, y = No..of.tillers)) +
  
  # Boxplot without visible outliers (jittered points replace them)
  geom_boxplot(aes(fill = Soil.type), outlier.shape = NA, alpha = 0.6) +
  
  # Jittered points for each observation
  geom_jitter(
    aes(shape = Treatment),
    width = 0.2,
    height = 0,
    size = 2.5,
    alpha = 0.9,
    color = "black"
  ) +
  
  # Create separate panels for each soil type
  facet_wrap(~Soil.type, scales = "free_x") +
  
  # Custom manual colors for Soil Types
  scale_fill_manual(
    name = "Soil Type",
    values = c("C" = "#F8766D", "N" = "#00BA38", "O" = "#619CFF"),
    labels = c("C - Conventional", "N - Natural", "O - Organic")
  ) +
  
  # Custom shapes for treatments (Circle, Triangle, Square)
  scale_shape_manual(
    name = "Treatment",
    values = c("J" = 16, "R" = 17, "V" = 15),
    labels = c("J - Jeevamrit", "R - 100% RDF", "V - Vermicompost")
  ) +
  
  # Axis labels
  labs(
    x = "Group",
    y = "No. of tillers"
  ) +
  
  # Clean theme with bold text for publication
  theme_minimal(base_size = 18) +
  theme(
    strip.text = element_text(face = "bold", size = 15),
    axis.text.x = element_text(face = "bold", angle = 45, hjust = 1),
    axis.text.y = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold", color = "black"),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    legend.position = "right"
  )

# ------------------------------------------------------------
# Display plot
# ------------------------------------------------------------
print(p_box)

# ------------------------------------------------------------
# Save figure (high resolution 600 dpi)
# ------------------------------------------------------------
ggsave(
  "Boxplot_Tillers.png",
  p_box,
  width = 10,
  height = 6,
  dpi = 600
)

