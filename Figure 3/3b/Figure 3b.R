# ===============================
# LEfSe LDA Barplot – Genus Level
# ===============================

# -----------------------------
# 1️⃣ Load required packages
# -----------------------------
library(tidyverse)
library(ggplot2)

# -----------------------------
# 2️⃣ Load LEfSe genus results
# -----------------------------
lefse_genus <- read.csv(
  "/home/student7/Downloads/LEfSe_Genus_Results.csv",
  stringsAsFactors = FALSE
)

# -----------------------------
# 3️⃣ Basic filtering & ordering
# -----------------------------
lefse_genus <- lefse_genus %>%
  filter(!is.na(Genus), Genus != "") %>%          # keep valid genera
  arrange(Group, desc(LDA)) %>%                   # order by group & LDA
  mutate(
    Genus = factor(Genus, levels = unique(Genus)),  # preserve plot order
    Group = factor(
      Group,
      levels = c("C_R", "C_V", "N_J", "N_R", "N_V", "O_J", "O_R", "O_V")
    )
  )

# -----------------------------
# 4️⃣ Plot LDA barplot
# -----------------------------
p <- ggplot(lefse_genus, aes(x = Genus, y = LDA, fill = Group)) +
  geom_bar(
    stat = "identity",
    width = 0.7,
    color = "black",
    linewidth = 0.2
  ) +
  coord_flip() +
  theme_minimal(base_size = 12) +
  labs(
    x = "Genus",
    y = "LDA Score",
    fill = "Group"
  ) +
  scale_fill_brewer(
    palette = "Set3",
    guide = guide_legend(reverse = TRUE)
  ) +
  theme(
    axis.text.y  = element_text(color = "black", face = "bold", size = 9),
    axis.text.x  = element_text(color = "black", face = "bold", size = 10),
    axis.title.x = element_text(color = "black", face = "bold", size = 13),
    axis.title.y = element_text(color = "black", face = "bold", size = 13),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    legend.title = element_text(face = "bold"),
    legend.text  = element_text(face = "bold")
  )

# -----------------------------
# 5️⃣ Display plot
# -----------------------------
print(p)

# -----------------------------
# 6️⃣ Save high-resolution figure
# -----------------------------
ggsave(
  filename = "LEfSe_Genus_LDA_Barplot.png",
  plot = p,
  width = 12,
  height = 10,
  dpi = 600
)

