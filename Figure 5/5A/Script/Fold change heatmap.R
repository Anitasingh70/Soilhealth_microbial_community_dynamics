library(dplyr)
library(tidyr)
library(pheatmap)
library(RColorBrewer)

# ----------------------------
# 1. Read data
# ----------------------------
df <- read.csv(
  "/home/student7/Documents/picrustcnp.csv",
  check.names = FALSE
)

# ----------------------------
# 2. Create metadata
# ----------------------------
sample_cols <- colnames(df)[3:ncol(df)]

metadata <- data.frame(
  sample_id = sample_cols,
  soil = substr(sample_cols, 1, 1),
  treatment = substr(sample_cols, 3, 3)
)

metadata$Group <- paste(
  metadata$soil,
  metadata$treatment,
  sep = "_"
)

# ----------------------------
# 3. Convert to long format
# ----------------------------
long_df <- df %>%
  pivot_longer(
    cols = all_of(sample_cols),
    names_to = "sample_id",
    values_to = "abundance"
  ) %>%
  left_join(metadata, by = "sample_id")

# ----------------------------
# 4. Mean abundance per group
# ----------------------------
summary_df <- long_df %>%
  group_by(Pathway, Description, Group) %>%
  summarise(
    mean_abundance = mean(abundance),
    .groups = "drop"
  )

# ----------------------------
# 5. Calculate log10 fold change
# relative to C_R
# ----------------------------
summary_df <- summary_df %>%
  group_by(Pathway, Description) %>%
  mutate(
    CR_mean = mean_abundance[Group == "C_R"],
    fold_change = mean_abundance / CR_mean,
    log10_FC = log10(fold_change)
  ) %>%
  ungroup()

# ----------------------------
# 6. Convert to matrix
# ----------------------------
heat_df <- summary_df %>%
  select(Pathway, Description, Group, log10_FC) %>%
  pivot_wider(
    names_from = Group,
    values_from = log10_FC
  )

# ----------------------------
# 7. Keep ONLY gene names
# on y-axis
# ----------------------------
heat_matrix <- as.data.frame(heat_df)

rownames(heat_matrix) <- heat_matrix$Description

heat_matrix <- heat_matrix[, -(1:2)]

heat_matrix <- as.matrix(heat_matrix)

# ----------------------------
# 8. Column order
# ----------------------------
heat_matrix <- heat_matrix[, c(
  "C_J", "C_R", "C_V",
  "O_J", "O_R", "O_V",
  "N_J", "N_R", "N_V"
)]

# ----------------------------
# 9. Arrange genes pathway-wise
# (NO ROW CLUSTERING)
# ----------------------------
pathway_order <- c(
  "Cellulose",
  "Xylan",
  "Pectin",
  "Hemicellulose",
  "Chitin",
  "Starch",
  "Central carbon metabolism",
  "Organic phosphorous",
  "Organic nitrogen"
)

heat_df$Pathway <- factor(
  heat_df$Pathway,
  levels = pathway_order
)

heat_df <- heat_df %>%
  arrange(Pathway)

heat_matrix <- heat_matrix[
  heat_df$Description,
]

# ----------------------------
# 10. Row annotation
# ----------------------------
annotation_row <- data.frame(
  Pathway = heat_df$Pathway
)

rownames(annotation_row) <- heat_df$Description

# ----------------------------
# 11. Annotation colors
# ----------------------------
ann_colors <- list(
  Pathway = c(
    "Cellulose" = "#8c510a",
    "Xylan" = "#bf812d",
    "Pectin" = "#dfc27d",
    "Hemicellulose" = "#f6e8c3",
    "Chitin" = "#80cdc1",
    "Starch" = "#35978f",
    "Central carbon metabolism" = "#01665e",
    "Organic phosphorous" = "#4daf4a",
    "Organic nitrogen" = "#377eb8"
  )
)

# ----------------------------
# 12. Heatmap colors
# ----------------------------
heat_colors <- colorRampPalette(
  c("navy", "white", "red")
)(100)

# ============================================================
# FINAL HEATMAP
# ============================================================

p <- pheatmap(
  heat_matrix,
  
  color = heat_colors,
  
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  
  annotation_row = annotation_row,
  annotation_colors = ann_colors,
  
  border_color = "black",
  
  cellwidth = 25,
  cellheight = 12,
  
  fontsize_row = 10,
  fontsize_col = 10,
  
  treeheight_row = 0,
  treeheight_col = 50,
  
  main = "PICRUSt2 Functional Gene Enrichment\n(log10 fold change relative to C_R)",
  
  fontsize = 10,
)


# ============================================================
# SAVE FIGURE AS PDF
# ============================================================
# ============================================================
# SAVE FIGURE AS PDF
# ============================================================

pdf(
  file = "/home/student7/Documents/PICRUSt2_CNP_heatmap.pdf",
  width = 14,
  height = 20
)

print(
  pheatmap(
    heat_matrix,
    
    color = heat_colors,
    
    cluster_rows = FALSE,
    cluster_cols = TRUE,
    
    annotation_row = annotation_row,
    annotation_colors = ann_colors,
    
    border_color = "black",
    
    cellwidth = 25,
    cellheight = 12,
    
    fontsize_row = 10,
    fontsize_col = 10,
    
    treeheight_row = 0,
    treeheight_col = 50,
    
    main = "PICRUSt2 Functional Gene Enrichment\n(log10 fold change relative to C_R)",
    
    fontsize = 10
  )
)

dev.off()
