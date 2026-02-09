# ============================================================
# LEfSe LDA Barplot – Genus Level
# ============================================================
# Author: Anita
# Description:
# This script generates a LEfSe LDA barplot at the genus level
# using consistent group colors and ordering for publication
# and GitHub documentation.
# ============================================================


# -----------------------------
# 1️⃣ Load required libraries
# -----------------------------
library(tidyverse)
library(ggplot2)


# -----------------------------
# 2️⃣ Define consistent group colors and order
# -----------------------------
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


# -----------------------------
# 3️⃣ Load LEfSe genus results
# -----------------------------
lefse_genus <- read.csv(
  "/home/student7/Downloads/LEfSe_Genus_Results.csv",
  stringsAsFactors = FALSE
)


# -----------------------------
# 4️⃣ Filter and prepare data
# -----------------------------
lefse_genus <- lefse_genus %>%
  filter(!is.na(Genus), Genus != "") %>%          # keep valid genera
  arrange(Group, desc(LDA)) %>%                   # order by group and LDA
  mutate(
    Genus = factor(Genus, levels = unique(Genus)),
    Group = factor(Group, levels = group_order)
  )


# -----------------------------
# 5️⃣ Create LEfSe LDA barplot
# -----------------------------
p <- ggplot(lefse_genus, aes(x = Genus, y = LDA, fill = Group)) +
  geom_bar(
    stat = "identity",
    width = 0.7,
    color = "black",
    linewidth = 0.2
  ) +
  coord_flip() +
  labs(
    x = "Genus",
    y = "LDA Score",
    fill = "Group"
  ) +
  scale_fill_manual(
    values = group_colors,
    limits = group_order,
    guide = guide_legend(reverse = TRUE)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y  = element_text(color = "black", face = "bold", size = 9),
    axis.text.x  = element_text(color = "black", face = "bold", size = 10),
    axis.title.x = element_text(color = "black", face = "bold", size = 13),
    axis.title.y = element_text(color = "black", face = "bold", size = 13),
    
    legend.title = element_text(color = "black", face = "bold"),
    legend.text  = element_text(color = "black", face = "bold"),
    
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank()
  )


# -----------------------------
# 6️⃣ Display plot
# -----------------------------
print(p)


# -----------------------------
# 7️⃣ Save high-resolution figure
# -----------------------------
ggsave(
  filename = "LEfSe_Genus_LDA_Barplot.png",
  plot = p,
  width = 12,
  height = 10,
  dpi = 600
)

