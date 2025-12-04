# ---------------------------------------------------------
#  PERMANOVA workflow for microbial community analysis
#  - Two-way PERMANOVA (Soiltype × Treatment)
#  - Beta-dispersion (homogeneity of dispersion)
#  - Pairwise PERMANOVA for Treatment & Soiltype
# ---------------------------------------------------------

# ---- Load required packages ----
library(vegan)          # For PERMANOVA (adonis2), distance matrices, betadisper
library(dplyr)          # For data manipulation
library(pairwiseAdonis) # For pairwise PERMANOVA comparisons


# ---- Load ASV and Metadata ----
asv <- read.csv(
  "/home/student7/Documents/AnitaSingh/OTU.csv",
  row.names = 1, 
  check.names = FALSE
)

meta <- read.csv(
  "/home/student7/Documents/AnitaSingh/metadata.csv"
)

# Ensure sample order in metadata matches ASV table
meta <- meta[match(colnames(asv), meta$Code), ]

# Should return TRUE if samples align correctly
all(colnames(asv) == meta$Code)


# ---- Convert ASV table to Relative Abundance ----
asv_mat <- t(asv)                           # Transpose: samples as rows
asv_rel <- decostand(asv_mat, method = "total")  # Normalize by total reads per sample


# ---- Compute Bray–Curtis Distance Matrix ----
dist_bc <- vegdist(asv_rel, method = "bray")


# ---- Run Main PERMANOVA (Two-factor model) ----
# Tests the effects of Soiltype, Treatment, and their interaction
perma <- adonis2(
  dist_bc ~ Soiltype * Treatment,
  data = meta,
  permutations = 999,
  by = "terms"
)

print(perma)

# ---- Test Homogeneity of Dispersion (Beta-dispersion) ----
# Required to confirm validity of PERMANOVA assumptions

# Dispersion for Soiltype
disp_st <- betadisper(dist_bc, meta$Soiltype)
anova(disp_st)

# Dispersion for Treatment
disp_tr <- betadisper(dist_bc, meta$Treatment)
anova(disp_tr)

# ---- Pairwise PERMANOVA: Treatment ----
pair_treat <- pairwise.adonis(
  x = dist_bc,
  factors = meta$Treatment,
  perm = 999,
  p.adjust.m = "BH"   # Multiple testing correction
)

pair_treat

# ---- Pairwise PERMANOVA: Soiltype ----
pair_soil <- pairwise.adonis(
  x = dist_bc,
  factors = meta$Soiltype,
  perm = 999,
  p.adjust.m = "BH"   # Multiple testing correction
)

pair_soil

