## Faceted by Soil type
rm(list = ls())

library(tidyverse)

# -----------------------------
# Read data
# -----------------------------
df <- read.csv(
  "Supplementary figures/Figure S9/Raw file/AWCD.csv",
  check.names = FALSE
)

# -----------------------------
# Rename columns
# -----------------------------
colnames(df) <- c(
  "Time",
  "C_R","C_R_SE",
  "C_V","C_V_SE",
  "C_J","C_J_SE",
  "O_V","O_V_SE",
  "O_R","O_R_SE",
  "O_J","O_J_SE",
  "N_J","N_J_SE",
  "N_R","N_R_SE",
  "N_V","N_V_SE"
)

# -----------------------------
# Convert Mean to long format
# -----------------------------
mean_df <- df %>%
  select(Time, matches("^[CON]_[RVJ]$")) %>%
  pivot_longer(
    -Time,
    names_to = "Soil_Treat",
    values_to = "Mean"
  )

# -----------------------------
# Convert SE to long format
# -----------------------------
se_df <- df %>%
  select(Time, matches("_SE$")) %>%
  pivot_longer(
    -Time,
    names_to = "Soil_Treat",
    values_to = "SE"
  ) %>%
  mutate(Soil_Treat = gsub("_SE", "", Soil_Treat))

# -----------------------------
# Merge Mean + SE
# -----------------------------
df_long <- left_join(mean_df, se_df,
                     by = c("Time","Soil_Treat"))

# -----------------------------
# Separate Soil and Treatment
# -----------------------------
df_long <- df_long %>%
  separate(Soil_Treat, into = c("Soil","Treatment"), sep = "_")

# -----------------------------
# Rename labels
# -----------------------------
df_long$Treatment <- recode(df_long$Treatment,
                            R = "RDF",
                            V = "Vermicompost",
                            J = "Jeevamrit")

df_long$Soil <- recode(df_long$Soil,
                       C = "Conventional soil",
                       N = "Natural soil",
                       O = "Organic soil")

# -----------------------------
# Plot AWCD curves
# -----------------------------
p <- ggplot(df_long,
            aes(Time, Mean,
                color = Treatment,
                shape = Treatment,
                group = Treatment)) +
  
  geom_line(linewidth = 1) +
  
  geom_point(size = 3) +
  
  geom_errorbar(
    aes(ymin = Mean - SE,
        ymax = Mean + SE),
    width = 4,
    linewidth = 0.6
  ) +
  
  facet_wrap(~Soil, nrow = 1) +
  
  scale_color_manual(values = c(
    "RDF" = "#F8766D",
    "Jeevamrit" = "#00BA38",
    "Vermicompost" = "#619CFF"
  )) +
  
  scale_y_continuous(
    limits = c(0,1.2),
    breaks = seq(0,1.2,0.4)
  ) +
  
  labs(
    x = "Incubation time (h)",
    y = "Average Well Color Development (AWCD)",
    color = "Treatment",
    shape = "Treatment"
  ) +
  
  theme_bw() +
  
  theme(
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(face = "bold", size = 10),
    strip.text = element_text(face = "bold", size = 10),
    legend.title = element_text(face = "bold")
  )

p

# -----------------------------
# Save figure (square panels)
# -----------------------------
ggsave(
  "AWCD_curves.png",
  p,
  width = 10,
  height = 4,
  dpi = 600
)





##Faceted by treatment
rm(list = ls())

library(tidyverse)

# -----------------------------
# Read data
# -----------------------------
df <- read.csv(
  "Supplementary figures/Figure S9/Raw file/AWCD.csv",
  check.names = FALSE
)

# -----------------------------
# Rename columns
# -----------------------------
colnames(df) <- c(
  "Time",
  "C_R","C_R_SE",
  "C_V","C_V_SE",
  "C_J","C_J_SE",
  "O_V","O_V_SE",
  "O_R","O_R_SE",
  "O_J","O_J_SE",
  "N_J","N_J_SE",
  "N_R","N_R_SE",
  "N_V","N_V_SE"
)

# -----------------------------
# Convert Mean to long format
# -----------------------------
mean_df <- df %>%
  select(Time, matches("^[CON]_[RVJ]$")) %>%
  pivot_longer(
    -Time,
    names_to = "Soil_Treat",
    values_to = "Mean"
  )

# -----------------------------
# Convert SE to long format
# -----------------------------
se_df <- df %>%
  select(Time, matches("_SE$")) %>%
  pivot_longer(
    -Time,
    names_to = "Soil_Treat",
    values_to = "SE"
  ) %>%
  mutate(Soil_Treat = gsub("_SE","",Soil_Treat))

# -----------------------------
# Merge Mean + SE
# -----------------------------
df_long <- left_join(mean_df, se_df,
                     by = c("Time","Soil_Treat"))

# -----------------------------
# Separate Soil and Treatment
# -----------------------------
df_long <- df_long %>%
  separate(Soil_Treat, into = c("Soil","Treatment"), sep = "_")

# -----------------------------
# Rename labels
# -----------------------------
df_long$Treatment <- recode(df_long$Treatment,
                            R = "RDF",
                            V = "Vermicompost",
                            J = "Jeevamrit")

df_long$Soil <- recode(df_long$Soil,
                       C = "Conventional soil",
                       N = "Natural soil",
                       O = "Organic soil")

# -----------------------------
# Plot (Faceted by Treatment)
# -----------------------------
p <- ggplot(df_long,
            aes(Time, Mean,
                color = Soil,
                shape = Soil,
                group = Soil)) +
  
  geom_line(linewidth = 1) +
  
  geom_point(size = 3) +
  
  geom_errorbar(
    aes(ymin = Mean - SE,
        ymax = Mean + SE),
    width = 4,
    linewidth = 0.6
  ) +
  
  facet_wrap(~Treatment, nrow = 1) +
  
  scale_color_manual(values = c(
    "Conventional soil" = "#F8766D",
    "Natural soil" = "#00BA38",
    "Organic soil" = "#619CFF"
  )) +
  
  scale_y_continuous(
    limits = c(0,1.2),
    breaks = seq(0,1.2,0.4)
  ) +
  
  labs(
    x = "Incubation time (h)",
    y = "Average Well Color Development (AWCD)",
    color = "Soil type",
    shape = "Soil type"
  ) +
  
  theme_bw() +
  
  theme(
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(face = "bold", size = 10),
    strip.text = element_text(face = "bold", size = 10),
    legend.title = element_text(face = "bold")
  )

p

# -----------------------------
# Save figure
# -----------------------------
ggsave(
  "AWCD_curves_by_treatment.png",
  p,
  width = 10,
  height = 4,
  dpi = 600
)
