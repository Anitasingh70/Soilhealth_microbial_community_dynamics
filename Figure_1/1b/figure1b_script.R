# Load required library
library(tidyverse)

# Read the CSV file
df <- read.csv("C:/Users/Anita Singh/OneDrive/Desktop/Soilhealth/Shoot_Rootdryweight.csv")

# Rename and prepare grouping
df <- df %>%
  rename(
    SoilType = Soil.type,
    ShootWeight = Shoot.dry.weight..g.,
    RootWeight = Root.dry.weight..g.
  ) %>%
  mutate(Group = paste(SoilType, Treatment, sep = "_"))

# Summarize means and SE
summary_df <- df %>%
  group_by(Group) %>%
  summarise(
    ShootMean = mean(ShootWeight, na.rm = TRUE),
    ShootSE = sd(ShootWeight, na.rm = TRUE) / sqrt(n()),
    RootMean = mean(RootWeight, na.rm = TRUE),
    RootSE = sd(RootWeight, na.rm = TRUE) / sqrt(n())
  )

# Plot
ggplot(summary_df, aes(x = Group)) +
  # Shoot bars
  geom_bar(aes(y = ShootMean), stat = "identity", fill = "#228B22", width = 0.6) +
  geom_errorbar(aes(ymin = ShootMean - ShootSE, ymax = ShootMean + ShootSE), width = 0.2, color = "#004d00") +
  
  # Root bars (inverted)
  geom_bar(aes(y = -RootMean), stat = "identity", fill = "#8B4513", width = 0.6) +
  geom_errorbar(aes(ymin = -RootMean - RootSE, ymax = -RootMean + RootSE), width = 0.2, color = "#5C3317") +
  
  # Raw points
  geom_jitter(data = df, aes(x = Group, y = ShootWeight), width = 0.15, color = "black", alpha = 0.5, size = 1.8) +
  geom_jitter(data = df, aes(x = Group, y = -RootWeight), width = 0.15, color = "black", alpha = 0.5, size = 1.8) +
  
  # Axis line
  geom_hline(yintercept = 0, color = "black") +
  
  # Labels and theme
  labs(
    y = "",  # Empty label for combined axis
    x = "Group"
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 18),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 12, margin = margin(t = 10, b = 10)),
    axis.title = element_blank(),
    axis.title.x = element_text(face = "bold", size = 18),  # Adjust size here
    plot.margin = margin(10, 10, 10, 60)  # Increase left margin for visibility
  ) +
  annotate("text", x = 0.5, y = max(summary_df$ShootMean) * 0.8, label = "Shoot dry weight (g)", 
           vjust = -5.5, hjust = 0.55, color = "black", size = 6, angle = 90, fontface = "bold") +
  annotate("text", x = 0.5, y = min(-summary_df$RootMean) * 1.05, label = "Root dry weight (g)", 
           vjust = -5.5, hjust = 0.35, color = "black", size = 6, angle = 90, fontface = "bold") +
  coord_cartesian(clip = "off")  # Allow text to be outside the plot

ggsave("Divergence_Rootshoot_Soil_Treatment.png", 
       width = 10, height = 6, dpi = 600)
##RDA plot

