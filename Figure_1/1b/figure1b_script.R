# Environment setup
# ------------------------------------------
rm(list = ls())  # Clear environment

# ============================================================
#     Divergence Plot: Shoot vs Root Dry Weight (± SE)
# ============================================================

# ------------------------------------------------------------
# Load required library
# ------------------------------------------------------------
library(tidyverse)

# ------------------------------------------------------------
# Read input CSV file
# ------------------------------------------------------------
df <- read.csv("/home/student7/AnitaSingh/Shoot_Rootdryweight.csv")

# ------------------------------------------------------------
# Data preparation
#   • Rename important columns
#   • Create Group = SoilType_Treatment
# ------------------------------------------------------------
df <- df %>%
  rename(
    SoilType    = Soil.type,
    ShootWeight = Shoot.dry.weight,
    RootWeight  = Root.dry.weight
  ) %>%
  mutate(Group = paste(SoilType, Treatment, sep = "_"))

# ------------------------------------------------------------
# Compute group-wise mean and standard error (SE)
# ------------------------------------------------------------
summary_df <- df %>%
  group_by(Group) %>%
  summarise(
    ShootMean = mean(ShootWeight, na.rm = TRUE),
    ShootSE   = sd(ShootWeight,  na.rm = TRUE) / sqrt(n()),
    RootMean  = mean(RootWeight, na.rm = TRUE),
    RootSE    = sd(RootWeight,  na.rm = TRUE) / sqrt(n())
  )

# ------------------------------------------------------------
# Plot: Diverging bar plot
#   • Shoot bars go UP (+)
#   • Root bars go DOWN (-)
#   • Jittered raw data shown for both
#   • Error bars shown for both
# ------------------------------------------------------------
ggplot(summary_df, aes(x = Group)) +
  
  # --- Shoot dry weight (positive direction) ---
  geom_bar(aes(y = ShootMean), stat = "identity", fill = "#228B22", width = 0.6) +
  geom_errorbar(aes(ymin = ShootMean - ShootSE, ymax = ShootMean + ShootSE),
                width = 0.2, color = "#004d00") +
  
  # --- Root dry weight (negative direction) ---
  geom_bar(aes(y = -RootMean), stat = "identity", fill = "#8B4513", width = 0.6) +
  geom_errorbar(aes(ymin = -RootMean - RootSE, ymax = -RootMean + RootSE),
                width = 0.2, color = "#5C3317") +
  
  # --- Jittered raw data (Shoot & Root) ---
  geom_jitter(data = df, aes(x = Group, y = ShootWeight),
              width = 0.15, color = "black", alpha = 0.5, size = 1.8) +
  geom_jitter(data = df, aes(x = Group, y = -RootWeight),
              width = 0.15, color = "black", alpha = 0.5, size = 1.8) +
  
  # Zero reference line
  geom_hline(yintercept = 0, color = "black") +
  
  # --- Labels & theme ---
  labs(
    y = "",
    x = "Group"
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, face = "bold", size = 18),
    axis.text.y  = element_text(face = "bold"),
    plot.title   = element_text(face = "bold", hjust = 0.5, size = 12,
                                margin = margin(t = 10, b = 10)),
    axis.title.x = element_text(face = "bold", size = 18),
    plot.margin  = margin(10, 10, 10, 60)   # extra left margin
  ) +
  
  # --- Axis annotations (vertical labels) ---
  annotate("text",
           x = 0.5,
           y = max(summary_df$ShootMean) * 0.8,
           label = "Shoot dry weight (g)",
           vjust = -5.5, hjust = 0.55,
           color = "black", size = 6, angle = 90,
           fontface = "bold") +
  
  annotate("text",
           x = 0.5,
           y = min(-summary_df$RootMean) * 1.05,
           label = "Root dry weight (g)",
           vjust = -5.5, hjust = 0.35,
           color = "black", size = 6, angle = 90,
           fontface = "bold") +
  
  # Allow annotations outside the plotting area
  coord_cartesian(clip = "off")

# ------------------------------------------------------------
# Save the final figure (600 dpi)
# ------------------------------------------------------------
ggsave("Divergence_Shootroot_dryweight.png",
       width = 10, height = 6, dpi = 600)
