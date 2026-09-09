Table S14
install.packages("ineq")
library(vegan)
library(ineq)

# -----------------------------------
# 1. Read data
# -----------------------------------
df <- read.csv(
  "Supplementary tables/Table S14/Raw file/72hourr1.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# -----------------------------------
# 2. Set sample names
# -----------------------------------
rownames(df) <- df$Sample

# remove sample column
df <- df[, -1]

# convert all columns to numeric
df[] <- lapply(df, as.numeric)

# -----------------------------------
# 3. Shannon diversity
# -----------------------------------
shannon <- diversity(
  df,
  index = "shannon"
)

# -----------------------------------
# 4. Simpson diversity
# vegan gives:
# 1 - D
# -----------------------------------
simpson <- diversity(
  df,
  index = "simpson"
)

# -----------------------------------
# 5. Species richness (S)
# number of utilized substrates
# -----------------------------------
S <- specnumber(df)

# total activity
N <- rowSums(df)

# -----------------------------------
# 6. Pielou's evenness
# J = H / ln(S)
# -----------------------------------
pielou <- shannon / log(S)

# -----------------------------------
# 7. Margalef richness
# (S - 1) / ln(N)
# -----------------------------------
margalef <- (S - 1) / log(N)

# -----------------------------------
# 8. McIntosh index
# U = sqrt(sum(n_i^2))
# McIntosh diversity = (N - U)/(N - sqrt(N))
# -----------------------------------

mcintosh <- apply(df, 1, function(x){
  
  N <- sum(x)
  
  U <- sqrt(sum(x^2))
  
  (N - U) / (N - sqrt(N))
})

# -----------------------------------
# 9. Gini coefficient
# -----------------------------------
gini <- apply(df, 1, function(x){
  
  ineq(x, type = "Gini")
})

# -----------------------------------
# 10. Final table
# -----------------------------------
diversity_indices <- data.frame(
  Sample = rownames(df),
  Shannon = shannon,
  Simpson = simpson,
  Pielou_Evenness = pielou,
  Margalef = margalef,
  McIntosh = mcintosh,
  Gini = gini
)

print(diversity_indices)

# -----------------------------------
# 11. Save results
# -----------------------------------
write.csv(
  diversity_indices,
  "Ecoplate_Diversity_Indices_72hr1.csv",
  row.names = FALSE
)

##Similarly, repeat for 72hour r2 and r3 files

#Statistical test on the diversity indices
# =========================================================
# LOAD PACKAGES
# =========================================================
library(dplyr)
library(tidyr)
library(emmeans)
library(multcomp)
library(multcompView)

# =========================================================
# READ DATA
# =========================================================
df <- read.csv(
"Supplementary tables/Table S14/Raw file/biologdiversity.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# =========================================================
# EXTRACT METADATA
# =========================================================
df <- df %>%
  mutate(
    Soil = sub("_.*", "", Sample),
    Treatment = sub(".*_", "", Sample)
  )

# =========================================================
# CONVERT TO LONG FORMAT
# =========================================================

# -----------------------------
# Shannon
# -----------------------------
shannon_long <- df %>%
  dplyr::select(Sample, Soil, Treatment, starts_with("Shannon")) %>%
  pivot_longer(
    cols = starts_with("Shannon"),
    names_to = "Replicate",
    values_to = "Value"
  ) %>%
  mutate(Index = "Shannon")

# -----------------------------
# Pielou
# -----------------------------
pielou_long <- df %>%
  dplyr::select(Sample, Soil, Treatment, starts_with("Pielou")) %>%
  pivot_longer(
    cols = starts_with("Pielou"),
    names_to = "Replicate",
    values_to = "Value"
  ) %>%
  mutate(Index = "Pielou")

# -----------------------------
# Simpson
# -----------------------------
simpson_long <- df %>%
  dplyr::select(Sample, Soil, Treatment, starts_with("Simpson")) %>%
  pivot_longer(
    cols = starts_with("Simpson"),
    names_to = "Replicate",
    values_to = "Value"
  ) %>%
  mutate(Index = "Simpson")

# =========================================================
# COMBINE ALL INDICES
# =========================================================
all_long <- bind_rows(
  shannon_long,
  pielou_long,
  simpson_long
)

# =========================================================
# CALCULATE MEAN ± SD
# =========================================================
summary_table <- all_long %>%
  group_by(Index, Sample, Soil, Treatment) %>%
  summarise(
    Mean = mean(Value),
    SD = sd(Value),
    .groups = "drop"
  )

print(summary_table)

# =========================================================
# TWO-WAY ANOVA
# =========================================================

# =========================================================
# SHANNON
# =========================================================
shannon_data <- all_long %>%
  filter(Index == "Shannon")

anova_shannon <- aov(Value ~ Soil * Treatment, data = shannon_data)

cat("\n========================\n")
cat("SHANNON TWO-WAY ANOVA\n")
cat("========================\n")

summary(anova_shannon)

# =========================================================
# TUKEY POST-HOC
# =========================================================

shannon_emm <- emmeans(anova_shannon, ~ Soil * Treatment)

shannon_letters <- cld(
  shannon_emm,
  Letters = letters,
  adjust = "tukey"
)

print(shannon_letters)

# =========================================================
# PIELOU
# =========================================================
pielou_data <- all_long %>%
  filter(Index == "Pielou")

anova_pielou <- aov(Value ~ Soil * Treatment, data = pielou_data)

cat("\n========================\n")
cat("PIELOU TWO-WAY ANOVA\n")
cat("========================\n")

summary(anova_pielou)

pielou_emm <- emmeans(anova_pielou, ~ Soil * Treatment)

pielou_letters <- cld(
  pielou_emm,
  Letters = letters,
  adjust = "tukey"
)

print(pielou_letters)

# =========================================================
# SIMPSON
# =========================================================
simpson_data <- all_long %>%
  filter(Index == "Simpson")

anova_simpson <- aov(Value ~ Soil * Treatment, data = simpson_data)

cat("\n========================\n")
cat("SIMPSON TWO-WAY ANOVA\n")
cat("========================\n")

summary(anova_simpson)

simpson_emm <- emmeans(anova_simpson, ~ Soil * Treatment)

simpson_letters <- cld(
  simpson_emm,
  Letters = letters,
  adjust = "tukey"
)

print(simpson_letters)

# =========================================================
# CREATE FINAL TABLE
# =========================================================

# Shannon
shannon_summary <- shannon_data %>%
  group_by(Sample) %>%
  summarise(
    Mean = mean(Value),
    SD = sd(Value)
  )

shannon_summary$Letters <- shannon_letters$.group

# Pielou
pielou_summary <- pielou_data %>%
  group_by(Sample) %>%
  summarise(
    Mean = mean(Value),
    SD = sd(Value)
  )

pielou_summary$Letters <- pielou_letters$.group

# Simpson
simpson_summary <- simpson_data %>%
  group_by(Sample) %>%
  summarise(
    Mean = mean(Value),
    SD = sd(Value)
  )

simpson_summary$Letters <- simpson_letters$.group

# =========================================================
# FORMAT TABLE
# =========================================================

final_table <- data.frame(
  Sample = shannon_summary$Sample,
  
  Shannon = paste0(
    round(shannon_summary$Mean, 3),
    " ± ",
    round(shannon_summary$SD, 3),
    " ",
    shannon_summary$Letters
  ),
  
  Pielou = paste0(
    round(pielou_summary$Mean, 3),
    " ± ",
    round(pielou_summary$SD, 3),
    " ",
    pielou_summary$Letters
  ),
  
  Simpson = paste0(
    round(simpson_summary$Mean, 3),
    " ± ",
    round(simpson_summary$SD, 3),
    " ",
    simpson_summary$Letters
  )
)

print(final_table)

# =========================================================
# EXPORT TABLE
# =========================================================
write.csv(
  final_table,
  "Biolog_Diversity_Statistics.csv",
  row.names = FALSE
)

library(car)

# NORMALITY
shapiro.test(residuals(anova_shannon))

# HOMOGENEITY
leveneTest(Value ~ Soil * Treatment, data = shannon_data)

shapiro.test(residuals(anova_pielou))

leveneTest(Value ~ Soil * Treatment, data = pielou_data)

shapiro.test(residuals(anova_simpson))

leveneTest(Value ~ Soil * Treatment, data = simpson_data)
