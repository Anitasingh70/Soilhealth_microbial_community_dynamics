# ============================================================
# Spearman Correlation:
# Phylum/Class vs Edaphic Variables
# Taxa retained at mean relative abundance >1%
# ============================================================

rm(list = ls())

# ============================================================
# 1. Load packages
# ============================================================

library(dplyr)
library(Hmisc)
library(reshape2)
library(pheatmap)


# ============================================================
# 2. Load data
# ============================================================

tax <- read.csv(
  "Supplementary tables/Table S13/Raw file/ASVtaxonomy relative abundance.csv",
  row.names = 1,
  check.names = FALSE
)

meta <- read.csv(
  "Supplementary tables/Table S13/Raw file/soilmetadata.csv",
  row.names = 1,
  check.names = FALSE
)


# ============================================================
# 3. Identify sample columns and match sample order
# ============================================================

sample_cols <- grep(
  "^(C|O|N)_[RVJ]_[1-4]$",
  colnames(tax),
  value = TRUE
)

# Keep only samples present in both datasets
common_samples <- sample_cols[sample_cols %in% rownames(meta)]

# Reorder metadata to exactly match taxonomy sample order
meta <- meta[common_samples, ]

# Check
stopifnot(identical(common_samples, rownames(meta)))

cat("Number of samples:", length(common_samples), "\n")


# ============================================================
# 4. Environmental variables
# ============================================================

env <- meta[, c(
  "pH",
  "EC",
  "ORP",
  "Fe",
  "AP",
  "NitrateN",
  "AmmoniaN",
  "Total N",
  "SOC",
  "Dehydrogenase",
  "Phosphatase",
  "Urease"
)]

# Check for missing values
print(colSums(is.na(env)))


# ============================================================
#                    PHYLUM-LEVEL ANALYSIS
# ============================================================


# ------------------------------------------------------------
# 5. Aggregate ASVs → Phylum
# ------------------------------------------------------------

abundance_phy <- tax %>%
  dplyr::select(
    Phylum,
    dplyr::all_of(common_samples)
  ) %>%
  filter(
    !is.na(Phylum),
    Phylum != ""
  )

phyla_abund <- abundance_phy %>%
  group_by(Phylum) %>%
  summarise(
    across(
      all_of(common_samples),
      sum,
      na.rm = TRUE
    ),
    .groups = "drop"
  )


# ------------------------------------------------------------
# 6. Convert to samples × phyla matrix
# ------------------------------------------------------------

phyla_abund <- as.data.frame(phyla_abund)

rownames(phyla_abund) <- phyla_abund$Phylum
phyla_abund$Phylum <- NULL

phyla_mat <- t(as.matrix(phyla_abund))
phyla_mat <- as.data.frame(phyla_mat)

# Make sure samples are in the same order as metadata
phyla_mat <- phyla_mat[common_samples, , drop = FALSE]

stopifnot(identical(rownames(phyla_mat), rownames(meta)))


# ------------------------------------------------------------
# 7. Filter phyla by mean relative abundance >1%
# ------------------------------------------------------------

phyla_mean <- colMeans(phyla_mat, na.rm = TRUE)

phyla_keep <- phyla_mean[phyla_mean > 0.01]

phyla_mat_filt <- phyla_mat[
  ,
  names(phyla_keep),
  drop = FALSE
]

cat(
  "Number of phyla retained (>1%):",
  ncol(phyla_mat_filt),
  "\n"
)

print(sort(phyla_keep, decreasing = TRUE))


# ------------------------------------------------------------
# 8. Spearman correlation
# ------------------------------------------------------------

res_phy <- Hmisc::rcorr(
  as.matrix(phyla_mat_filt),
  as.matrix(env),
  type = "spearman"
)

cor_matrix_phy <- res_phy$r
p_matrix_phy   <- res_phy$P


# ------------------------------------------------------------
# 9. Extract Phylum × Environment correlations
# ------------------------------------------------------------

n_phy <- ncol(phyla_mat_filt)

cor_phy <- cor_matrix_phy[
  1:n_phy,
  (n_phy + 1):ncol(cor_matrix_phy),
  drop = FALSE
]

p_phy <- p_matrix_phy[
  1:n_phy,
  (n_phy + 1):ncol(p_matrix_phy),
  drop = FALSE
]


# ------------------------------------------------------------
# 10. BH multiple-testing correction
# ------------------------------------------------------------

p_phy_adj <- matrix(
  p.adjust(
    as.vector(p_phy),
    method = "BH"
  ),
  nrow = nrow(p_phy),
  ncol = ncol(p_phy),
  dimnames = dimnames(p_phy)
)


# ------------------------------------------------------------
# 11. Significance labels
# ------------------------------------------------------------

sig_phy <- ifelse(
  p_phy_adj < 0.001, "***",
  ifelse(
    p_phy_adj < 0.01, "**",
    ifelse(
      p_phy_adj < 0.05, "*", ""
    )
  )
)


# ------------------------------------------------------------
# 12. Save Phylum results
# ------------------------------------------------------------

cor_df_phy <- reshape2::melt(cor_phy)
p_df_phy   <- reshape2::melt(p_phy_adj)

colnames(cor_df_phy) <- c(
  "Phylum",
  "Variable",
  "Spearman_R"
)

colnames(p_df_phy) <- c(
  "Phylum",
  "Variable",
  "P_adj"
)

phy_final <- merge(
  cor_df_phy,
  p_df_phy,
  by = c("Phylum", "Variable")
)

phy_final$Significance <- ifelse(
  phy_final$P_adj < 0.001, "***",
  ifelse(
    phy_final$P_adj < 0.01, "**",
    ifelse(
      phy_final$P_adj < 0.05, "*", ""
    )
  )
)

write.csv(
  phy_final,
  "phyla_env_spearman_results.csv",
  row.names = FALSE
)


# ------------------------------------------------------------
# 13. Phylum heatmap
# ------------------------------------------------------------

pheatmap::pheatmap(
  cor_phy,
  display_numbers = sig_phy,
  number_color = "black",
  fontsize_number = 10,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "Phylum vs Edaphic Variables"
)


# ============================================================
#                     CLASS-LEVEL ANALYSIS
# ============================================================


# ------------------------------------------------------------
# 14. Aggregate ASVs → Class
# ------------------------------------------------------------

abundance_class <- tax %>%
  dplyr::select(
    Class,
    dplyr::all_of(common_samples)
  ) %>%
  filter(
    !is.na(Class),
    Class != ""
  )

class_abund <- abundance_class %>%
  group_by(Class) %>%
  summarise(
    across(
      all_of(common_samples),
      sum,
      na.rm = TRUE
    ),
    .groups = "drop"
  )


# ------------------------------------------------------------
# 15. Convert to samples × classes matrix
# ------------------------------------------------------------

class_abund <- as.data.frame(class_abund)

rownames(class_abund) <- class_abund$Class
class_abund$Class <- NULL

class_mat <- t(as.matrix(class_abund))
class_mat <- as.data.frame(class_mat)

# Match sample order
class_mat <- class_mat[common_samples, , drop = FALSE]

stopifnot(identical(rownames(class_mat), rownames(meta)))


# ------------------------------------------------------------
# 16. Filter classes by mean relative abundance >1%
# ------------------------------------------------------------

class_mean <- colMeans(class_mat, na.rm = TRUE)

class_keep <- class_mean[class_mean > 0.01]

class_mat_filt <- class_mat[
  ,
  names(class_keep),
  drop = FALSE
]

cat(
  "Number of classes retained (>1%):",
  ncol(class_mat_filt),
  "\n"
)

print(sort(class_keep, decreasing = TRUE))


# ------------------------------------------------------------
# 17. Spearman correlation
# ------------------------------------------------------------

res_class <- Hmisc::rcorr(
  as.matrix(class_mat_filt),
  as.matrix(env),
  type = "spearman"
)

cor_matrix_class <- res_class$r
p_matrix_class   <- res_class$P


# ------------------------------------------------------------
# 18. Extract Class × Environment correlations
# ------------------------------------------------------------

n_class <- ncol(class_mat_filt)

cor_class <- cor_matrix_class[
  1:n_class,
  (n_class + 1):ncol(cor_matrix_class),
  drop = FALSE
]

p_class <- p_matrix_class[
  1:n_class,
  (n_class + 1):ncol(p_matrix_class),
  drop = FALSE
]


# ------------------------------------------------------------
# 19. BH multiple-testing correction
# ------------------------------------------------------------

p_class_adj <- matrix(
  p.adjust(
    as.vector(p_class),
    method = "BH"
  ),
  nrow = nrow(p_class),
  ncol = ncol(p_class),
  dimnames = dimnames(p_class)
)


# ------------------------------------------------------------
# 20. Significance labels
# ------------------------------------------------------------

sig_class <- ifelse(
  p_class_adj < 0.001, "***",
  ifelse(
    p_class_adj < 0.01, "**",
    ifelse(
      p_class_adj < 0.05, "*", ""
    )
  )
)


# ------------------------------------------------------------
# 21. Save Class results
# ------------------------------------------------------------

cor_df_class <- reshape2::melt(cor_class)
p_df_class   <- reshape2::melt(p_class_adj)

colnames(cor_df_class) <- c(
  "Class",
  "Variable",
  "Spearman_R"
)

colnames(p_df_class) <- c(
  "Class",
  "Variable",
  "P_adj"
)

class_final <- merge(
  cor_df_class,
  p_df_class,
  by = c("Class", "Variable")
)

class_final$Significance <- ifelse(
  class_final$P_adj < 0.001, "***",
  ifelse(
    class_final$P_adj < 0.01, "**",
    ifelse(
      class_final$P_adj < 0.05, "*", ""
    )
  )
)

write.csv(
  class_final,
  "class_env_spearman_results.csv",
  row.names = FALSE
)


# ------------------------------------------------------------
# 22. Class heatmap
# ------------------------------------------------------------

pheatmap::pheatmap(
  cor_class,
  display_numbers = sig_class,
  number_color = "black",
  fontsize_number = 10,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "Class vs Edaphic Variables"
)


# ============================================================
# END
# ============================================================
