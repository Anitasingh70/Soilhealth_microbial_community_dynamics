# =========================================================
# COMMUNITY-LEVEL PHYSIOLOGICAL PROFILING (CLPP)
# Kmax substrate-group analysis
# ---------------------------------------------------------
# This workflow performs:
#
# 1. Grouping of 31 EcoPlate substrates into:
#    - Amino acids
#    - Amines
#    - Carbohydrates
#    - Carboxylic acids
#    - Phenolics
#    - Polymers
#
# 2. Among-treatment comparison
#    -> Do treatments differ for each substrate group?
#    Kruskal-Wallis: Kmax ~ Treatment
# =========================================================


# =========================================================
# LOAD PACKAGES
# =========================================================

library(tidyverse)
library(rstatix)
library(FSA)
library(ggpubr)


# =========================================================
# IMPORT DATA
# =========================================================

# Rows = samples/replicates
# Columns = 31 substrates

df <- read.csv(
  "Supplementary tables/Table S15/Raw file/sample substrate matrix.csv",
  row.names = 1,
  check.names = FALSE
)


# =========================================================
# EXTRACT TREATMENT NAMES
# Example:
# C_R_1 -> C_R
# =========================================================

df$Treatment <- gsub("_[0-9]+$", "", rownames(df))


# =========================================================
# DEFINE SUBSTRATE GROUPS
# =========================================================

# Amino acids
AA <- c("AA1","AA2","AA3","AA4","AA5","AA6")

# Amines
AM <- c("AM1","AM2")

# Carbohydrates
CH <- c(
  "CH1","CH2","CH3","CH4","CH5",
  "CH6","CH7","CH8","CH9","CH10"
)

# Carboxylic acids
CX <- c(
  "CX1","CX2","CX3","CX4",
  "CX5","CX6","CX7"
)

# Phenolics
PH <- c("PH1","PH2")

# Polymers
P <- c("P1","P2","P3","P4")


# =========================================================
# CALCULATE MEAN Kmax PER SUBSTRATE GROUP
# =========================================================

grouped_df <- df %>%
  
  mutate(
    
    Amino_Acids =
      rowMeans(select(., all_of(AA)), na.rm = TRUE),
    
    Amines =
      rowMeans(select(., all_of(AM)), na.rm = TRUE),
    
    Carbohydrates =
      rowMeans(select(., all_of(CH)), na.rm = TRUE),
    
    Carboxylic_Acids =
      rowMeans(select(., all_of(CX)), na.rm = TRUE),
    
    Phenolics =
      rowMeans(select(., all_of(PH)), na.rm = TRUE),
    
    Polymers =
      rowMeans(select(., all_of(P)), na.rm = TRUE)
  ) %>%
  
  select(
    Treatment,
    Amino_Acids,
    Amines,
    Carbohydrates,
    Carboxylic_Acids,
    Phenolics,
    Polymers
  )


# =========================================================
# CONVERT TO LONG FORMAT
# =========================================================

long_df <- grouped_df %>%
  
  pivot_longer(
    cols = -Treatment,
    names_to = "Substrate_Group",
    values_to = "Kmax"
  )


# =========================================================
# SUMMARY STATISTICS
# =========================================================

summary_stats <- long_df %>%
  
  group_by(Treatment, Substrate_Group) %>%
  
  summarise(
    Mean = mean(Kmax),
    SE   = sd(Kmax)/sqrt(n()),
    .groups = "drop"
  )


# SAVE SUMMARY TABLE

write.csv(
  summary_stats,
  "SubstrateGroup_Mean_SE.csv",
  row.names = FALSE
)


# =========================================================
# AMONG-TREATMENT EFFECT
# ---------------------------------------------------------
# QUESTION:
# Do treatments differ in utilization
# of each substrate group?
#
# TEST:
# Kmax ~ Treatment
# =========================================================

among_kw <- long_df %>%
  
  group_by(Substrate_Group) %>%
  
  kruskal_test(Kmax ~ Treatment)


print(among_kw)


write.csv(
  among_kw,
  "AmongTreatment_Kruskal.csv",
  row.names = FALSE
)
  
