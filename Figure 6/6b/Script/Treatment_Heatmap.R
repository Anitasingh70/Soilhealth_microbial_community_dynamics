library(dplyr)
library(pheatmap)

# =========================================================
# Read data
# =========================================================

treatment <- read.csv(
  "Figure 6/6b/Raw file/Treatment.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# =========================================================
# Average replicates for each group
# =========================================================

group_cols <- list(
  C_R = c("C_R_1","C_R_2","C_R_3"),
  C_V = c("C_V_1","C_V_2","C_V_3"),
  C_J = c("C_J_1","C_J_2","C_J_3"),
  O_R = c("O_R_1","O_R_2","O_R_3"),
  O_V = c("O_V_1","O_V_2","O_V_3"),
  O_J = c("O_J_1","O_J_2","O_J_3"),
  N_R = c("N_R_1","N_R_2","N_R_3"),
  N_V = c("N_V_1","N_V_2","N_V_3"),
  N_J = c("N_J_1","N_J_2","N_J_3")
)

for(g in names(group_cols)) {
  
  treatment[[g]] <- rowMeans(
    treatment[, group_cols[[g]]],
    na.rm = TRUE
  )
}

# =========================================================
# Sum metabolite abundances within each family
# =========================================================

family_data <- treatment[, c(
  "Class",
  "C_R","C_V","C_J",
  "O_R","O_V","O_J",
  "N_R","N_V","N_J"
)]

family_sum <- aggregate(
  . ~ Class,
  data = family_data,
  FUN = sum
)

# =========================================================
# Create heatmap matrix
# =========================================================

family_matrix <- as.matrix(
  family_sum[, -1]
)

rownames(family_matrix) <- family_sum$Class

# =========================================================
# Log transformation
# =========================================================

family_matrix <- log10(family_matrix + 1)

# =========================================================
# Save family heatmap
# =========================================================

pdf(
  "TreatmentMetabolite_Family_Heatmap.pdf",
  width = 10,
  height = 8
)

pheatmap(
  family_matrix,
  
  scale = "row",
  
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  
  fontsize_row = 12,
  fontsize_col = 12,
  
  border_color = NA,
  
  color = colorRampPalette(
    c("navy", "white", "firebrick3")
  )(100)
)

dev.off()
