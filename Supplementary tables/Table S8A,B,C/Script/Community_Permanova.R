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
  "Supplementary tables/Table S8A,B,C/Raw file/OTU.csv",
  row.names = 1, 
  check.names = FALSE
)

meta <- read.csv(
  "Supplementary tables/Table S8A,B,C/Raw file/metadata.csv"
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
#Permutation test for adonis under reduced model
#Terms added sequentially (first to last)
#Permutation: free
#Number of permutations: 999

#adonis2(formula = dist_bc ~ Soiltype * Treatment, data = meta, permutations = 999, by = "terms")
#                   Df SumOfSqs      R2      F Pr(>F)    
#Soiltype            2  0.46569 0.29292 8.1878  0.001 ***
#Treatment           2  0.23468 0.14761 4.1261  0.001 ***
#Soiltype:Treatment  4  0.12161 0.07649 1.0691  0.326    
#Residual           27  0.76783 0.48297                  
#Total              35  1.58981 1.00000                  
#---
#Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# ---- Test Homogeneity of Dispersion (Beta-dispersion) ----
# Required to confirm validity of PERMANOVA assumptions

# Dispersion for Soiltype
disp_st <- betadisper(dist_bc, meta$Soiltype)
anova(disp_st)
#Analysis of Variance Table

#Response: Distances
#          Df   Sum Sq   Mean Sq F value Pr(>F)
#Groups     2 0.003112 0.0015561  0.7005 0.5036
#Residuals 33 0.073311 0.0022215 

# Dispersion for Treatment
disp_tr <- betadisper(dist_bc, meta$Treatment)
anova(disp_tr)
#Analysis of Variance Table

#Response: Distances
#          Df   Sum Sq    Mean Sq F value Pr(>F)
#Groups     2 0.000091 0.00004542  0.0377  0.963
#Residuals 33 0.039762 0.00120490      

# ---- Pairwise PERMANOVA: Treatment ----
pair_treat <- pairwise.adonis(
  x = dist_bc,
  factors = meta$Treatment,
  perm = 999,
  p.adjust.m = "BH"   # Multiple testing correction
)

pair_treat
# pairs Df SumsOfSqs  F.Model         R2 p.value p.adjusted sig
#1 R vs V  1 0.0804757 1.940891 0.08107013   0.027      0.027   .
#2 R vs J  1 0.1055275 2.561207 0.10427853   0.006      0.009   *
#3 V vs J  1 0.1660120 4.096147 0.15696366   0.002      0.006   *

# ---- Pairwise PERMANOVA: Soiltype ----
pair_soil <- pairwise.adonis(
  x = dist_bc,
  factors = meta$Soiltype,
  perm = 999,
  p.adjust.m = "BH"   # Multiple testing correction
)

pair_soil
#pairs Df SumsOfSqs  F.Model        R2 p.value p.adjusted sig
#1 C vs O  1 0.1829639 5.141814 0.1894425   0.001      0.001  **
#2 C vs N  1 0.2162339 6.740131 0.2345198   0.001      0.001  **
#3 O vs N  1 0.2993442 8.669694 0.2826795   0.001      0.001  **
