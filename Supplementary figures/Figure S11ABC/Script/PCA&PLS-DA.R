##Figure S11A
# ============================================================
# 1. LOAD REQUIRED LIBRARIES
# ============================================================
library(dplyr)
library(tidyr)
library(ggplot2)
library(RColorBrewer)
library(readr)
library(FSA)
library(rcompanion)
library(scales)

# ============================================================
# 2. READ clean compounds table 
# ============================================================

df <- read_csv(
  "Supplementary figures/Figure S11/S11A/Raw file/clean_compounds.csv",
  show_col_types = FALSE
)

head(df)
colnames(df)
df2 <- as.data.frame(df)

rownames(df2) <- df2$Compound

df2$Compound <- NULL
df_log <- log2(df2 + 1)
mat <- t(df_log)
mat <- as.data.frame(mat)

metadata <- data.frame(
  Sample = rownames(mat)
)

parts <- strsplit(metadata$Sample, "_")

metadata$SoilType <- sapply(parts, `[`, 1)

metadata$Treatment <- sapply(parts, `[`, 2)

metadata$Replicate <- sapply(parts, `[`, 3)
metadata
pca <- prcomp(mat, scale. = TRUE)
scores <- as.data.frame(pca$x)
scores$SoilType <- metadata$SoilType
scores$Treatment <- metadata$Treatment
scores$Replicate <- metadata$Replicate
scores$Sample <- metadata$Sample

ggplot(scores,
       aes(x = PC1,
           y = PC2,
           color = SoilType,
           shape = Treatment)) +
  
  geom_point(size = 4) +
  
  theme_bw(base_size = 16) +
  
  labs(
    x = paste0(
      "PC1 (",
      round(summary(pca)$importance[2,1] * 100, 1),
      "%)"
    ),
    
    y = paste0(
      "PC2 (",
      round(summary(pca)$importance[2,2] * 100, 1),
      "%)"
    )
  ) +
  
  theme(
    # Plot title
    plot.title = element_text(
      size = 18,
      face = "bold",
      color = "black"
    ),
    
    # Axis titles
    axis.title = element_text(
      size = 16,
      face = "bold",
      color = "black"
    ),
    
    # Axis tick labels
    axis.text = element_text(
      size = 14,
      face = "bold",
      color = "black"
    ),
    
    # Legend titles
    legend.title = element_text(
      size = 15,
      face = "bold",
      color = "black"
    ),
    
    # Legend text
    legend.text = element_text(
      size = 15,
      face = "bold",
      color = "black"
    ),
    
    # Axis ticks
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.8
    )
  )

ggsave(
  "PCA_LCMS_Metabolome.png",
  width = 12,
  height = 8,
  dpi = 600,
  bg = "white"
)


##Figure S11B
# =========================================================
# PLS-DA FOR SOIL TYPES + SIGNIFICANT VIP METABOLITES
# Criteria:
# VIP > 1.5
# p-value < 0.01
# =========================================================

# -------------------------
# Load packages
# -------------------------
BiocManager::install("mixOmics")

library(mixOmics)
library(ggplot2)

# -------------------------
# Create soil factor
# -------------------------
soil <- as.factor(metadata$Soil)

# Check groups
soil
levels(soil)

# -------------------------
# Run PLS-DA
# -------------------------
plsda_res <- plsda(
  X = mat,
  Y = soil,
  ncomp = 2
)

# -------------------------
# PLS-DA score plot
# -------------------------
plotIndiv(
  plsda_res,
  comp = c(1, 2),
  group = soil,
  ind.names = FALSE,
  ellipse = TRUE,
  legend = TRUE,
  title = "PLS-DA of LC-MS Metabolome"
)

# -------------------------
# Cross-validation
# -------------------------
set.seed(123)

perf_plsda <- perf(
  plsda_res,
  validation = "Mfold",
  folds = 3,
  progressBar = TRUE,
  nrepeat = 10
)

# View classification error
perf_plsda$error.rate

# -------------------------
# Calculate VIP scores
# -------------------------
vip_scores <- vip(plsda_res)

vip_df <- data.frame(
  Metabolite = colnames(mat),
  VIP = vip_scores[, 1]
)

# Order by highest VIP
vip_df <- vip_df[order(-vip_df$VIP), ]

# View top metabolites
head(vip_df, 20)

# -------------------------
# Calculate ANOVA p-values
# -------------------------
pvals <- apply(mat, 2, function(x) {
  
  model <- aov(x ~ soil)
  
  summary(model)[[1]][["Pr(>F)"]][1]
})

# Create p-value dataframe
stats_df <- data.frame(
  Metabolite = names(pvals),
  pvalue = pvals
)

# -------------------------
# Merge VIP + p-values
# -------------------------
vip_stats <- merge(
  vip_df,
  stats_df,
  by = "Metabolite"
)

# -------------------------
# Select significant metabolites
# VIP > 1.5 AND p < 0.01
# -------------------------
sig_metabolites <- vip_stats[
  vip_stats$VIP > 1.5 &
    vip_stats$pvalue < 0.01,
]

# Order again by VIP
sig_metabolites <- sig_metabolites[
  order(-sig_metabolites$VIP),
]

# -------------------------
# View significant metabolites
# -------------------------
View(sig_metabolites)

# Check dimensions
dim(sig_metabolites)

# -------------------------
# Save results
# -------------------------
write.csv(
  sig_metabolites,
  "soiltype_significant_metabolites.csv",
  row.names = FALSE
)

# =========================================================
# OPTIONAL:
# Save all VIP scores with p-values
# =========================================================

write.csv(
  vip_stats,
  "all_metabolites_VIP_pvalues.csv",
  row.names = FALSE
)

# =========================================================
# INTERPRETATION
# =========================================================
# Metabolites retained here:
# 1. Contribute strongly to PLS-DA separation (VIP > 1.5)
# 2. Differ significantly among soil types (p < 0.01)
#
# These are your key discriminant metabolites
# for downstream biological interpretation,
# pathway analysis, and metabolite categorization.
# =========================================================

library(ggplot2)

# -------------------------
# Extract PLS-DA coordinates
# -------------------------

pls_df <- data.frame(
  Comp1 = plsda_res$variates$X[,1],
  Comp2 = plsda_res$variates$X[,2],
  Soil = metadata$Soil
)

# -------------------------
# PLS-DA score plot
# -------------------------

ggplot(
  pls_df,
  aes(
    x = Comp1,
    y = Comp2,
    color = Soil
  )
) +
  
  geom_point(size = 5) +
  
  stat_ellipse(
    aes(group = Soil),
    linewidth = 1,
    level = 0.95
  ) +
  
  scale_color_manual(
    values = c(
      "C" = "#F8766D",
      "N" = "#00BA38",
      "O" = "#619CFF"
    ),
    name = "SoilType"
  ) +
  
  scale_x_continuous(
    breaks = seq(-50, 75, by = 25)
  ) +
  
  scale_y_continuous(
    breaks = seq(-50, 75, by = 25)
  ) +
  
  theme_bw(base_size = 16) +
  
  theme(
    
    
    # Plot title
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      color = "black"
    ),
    
    # Axis titles
    axis.title = element_text(
      face = "bold",
      color = "black",
      size = 16
    ),
    
    # Axis tick labels
    axis.text = element_text(
      face = "bold",
      color = "black",
      size = 14
    ),
    
    # Legend title
    legend.title = element_text(
      face = "bold",
      color = "black",
      size = 15
    ),
    
    # Legend text
    legend.text = element_text(
      face = "bold",
      color = "black",
      size = 15
    ),
 
    # Tick marks
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.8
    )
  ) +
  
  labs(
    title = "PLS-DA",
    x = "X-variate 1 (34%)",
    y = "X-variate 2 (15%)"
  )


ggsave(
  "PLSDA_soiltype_plot.png",
  width = 12,
  height = 8,
  dpi = 600
)

##Output
# Create soil factor
> # -------------------------
> soil <- as.factor(metadata$Soil)
> # Check groups
> soil
 [1] C C C C C C C C C O O O O O O O O O N N N N N N N N N
Levels: C N O
> # -------------------------
> # Run PLS-DA
> # -------------------------
> plsda_res <- plsda(
+   X = mat,
+   Y = soil,
+   ncomp = 2
+ )
> # -------------------------
> # PLS-DA score plot
> # -------------------------
> plotIndiv(
+   plsda_res,
+   comp = c(1, 2),
+   group = soil,
+   ind.names = FALSE,
+   ellipse = TRUE,
+   legend = TRUE,
+   title = "PLS-DA of LC-MS Metabolome"
+ )
> # -------------------------
> # Cross-validation
> # -------------------------
> set.seed(123)
> perf_plsda <- perf(
+   plsda_res,
+   validation = "Mfold",
+   folds = 3,
+   progressBar = TRUE,
+   nrepeat = 10
+ )

comp 1 
  |=====================================================================================================================| 100%
comp 2 
  |=====================================================================================================================| 100%
> # View classification error
> perf_plsda$error.rate
$overall
       max.dist centroids.dist mahalanobis.dist
comp1 0.5000000       0.537037         0.537037
comp2 0.2740741       0.300000         0.262963

$BER
       max.dist centroids.dist mahalanobis.dist
comp1 0.5000000       0.537037         0.537037
comp2 0.2740741       0.300000         0.262963


##Figure S11C
# =========================================================
# PLS-DA FOR TREATMENTS + SIGNIFICANT VIP METABOLITES
# Criteria:
# VIP > 1.5
# p-value < 0.01
# =========================================================

# -------------------------
# Load packages
# -------------------------
BiocManager::install("mixOmics")

library(mixOmics)
library(ggplot2)

# -------------------------
# Create treatment factor
# -------------------------
treatment <- as.factor(metadata$Treatment)

# Check groups
treatment
levels(treatment)

# -------------------------
# Run PLS-DA
# -------------------------
plsda_res <- plsda(
  X = mat,
  Y = treatment,
  ncomp = 2
)

# -------------------------
# PLS-DA score plot
# -------------------------
plotIndiv(
  plsda_res,
  comp = c(1, 2),
  group = treatment,
  ind.names = FALSE,
  ellipse = TRUE,
  legend = TRUE,
  title = "PLS-DA of LC-MS Metabolome"
)

# -------------------------
# Cross-validation
# -------------------------
set.seed(123)

perf_plsda <- perf(
  plsda_res,
  validation = "Mfold",
  folds = 3,
  progressBar = TRUE,
  nrepeat = 10
)

# View classification error
perf_plsda$error.rate

# -------------------------
# Calculate VIP scores
# -------------------------
vip_scores <- vip(plsda_res)

vip_df <- data.frame(
  Metabolite = colnames(mat),
  VIP = vip_scores[, 1]
)

# Order by highest VIP
vip_df <- vip_df[order(-vip_df$VIP), ]

# View top metabolites
head(vip_df, 20)

# -------------------------
# Calculate ANOVA p-values
# -------------------------
pvals <- apply(mat, 2, function(x) {
  
  model <- aov(x ~ treatment)
  
  summary(model)[[1]][["Pr(>F)"]][1]
})

# Create p-value dataframe
stats_df <- data.frame(
  Metabolite = names(pvals),
  pvalue = pvals
)

# -------------------------
# Merge VIP + p-values
# -------------------------
vip_stats <- merge(
  vip_df,
  stats_df,
  by = "Metabolite"
)

# -------------------------
# Select significant metabolites
# VIP > 1.5 AND p < 0.01
# -------------------------
sig_metabolites <- vip_stats[
  vip_stats$VIP > 1.5 &
    vip_stats$pvalue < 0.01,
]

# Order again by VIP
sig_metabolites <- sig_metabolites[
  order(-sig_metabolites$VIP),
]

# -------------------------
# View significant metabolites
# -------------------------
View(sig_metabolites)

# Check dimensions
dim(sig_metabolites)

# -------------------------
# Save results
# -------------------------
write.csv(
  sig_metabolites,
  "treatment_significant_metabolites.csv",
  row.names = FALSE
)

# =========================================================
# OPTIONAL:
# Save all VIP scores with p-values
# =========================================================

write.csv(
  vip_stats,
  "all_treatment_metabolites_VIP_pvalues.csv",
  row.names = FALSE
)

# =========================================================
# INTERPRETATION
# =========================================================
# Metabolites retained here:
# 1. Contribute strongly to PLS-DA separation (VIP > 1.5)
# 2. Differ significantly among treatments (p < 0.01)
#
# These are your key discriminant metabolites
# for downstream biological interpretation,
# pathway analysis, and metabolite categorization.
# =========================================================

# -------------------------
# Extract PLS-DA coordinates
# -------------------------

pls_df <- data.frame(
  Comp1 = plsda_res$variates$X[,1],
  Comp2 = plsda_res$variates$X[,2],
  Treatment = metadata$Treatment
)

# -------------------------
# PLS-DA score plot
# -------------------------

ggplot(
  pls_df,
  aes(
    x = Comp1,
    y = Comp2,
    color = Treatment
  )
) +
  
  geom_point(size = 5) +
  
  stat_ellipse(
    aes(group = Treatment),
    linewidth = 1,
    level = 0.95
  ) +
  
  scale_color_manual(
    values = c(
      "J" = "#00BA38",   # green
      "R" = "#F8766D",   # red
      "V" = "#619CFF"    # blue
    ),
    name = "Treatment"
  ) +
  
  scale_x_continuous(
    breaks = seq(-50, 75, by = 25)
  ) +
  
  scale_y_continuous(
    breaks = seq(-50, 75, by = 25)
  ) +
  
  theme_bw(base_size = 16) +
  
  theme(
    
    # Plot title
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      color = "black"
    ),
    
    # Axis titles
    axis.title = element_text(
      face = "bold",
      color = "black",
      size = 16
    ),
    
    # Axis tick labels
    axis.text = element_text(
      face = "bold",
      color = "black",
      size = 14
    ),
    
    # Legend title
    legend.title = element_text(
      face = "bold",
      color = "black",
      size = 15
    ),
    
    # Legend text
    legend.text = element_text(
      face = "bold",
      color = "black",
      size = 15
    ),
    
    # Tick marks
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.8
    )
  ) +
  
  labs(
    title = "PLS-DA",
    x = "X-variate 1 (37%)",
    y = "X-variate 2 (13%)"
  )

# -------------------------
# Save plot
# -------------------------

ggsave(
  "PLSDA_treatment_plot.png",
  width = 12,
  height = 8,
  dpi = 600
)

##Output
treatment <- as.factor(metadata$Treatment)
> # Check groups
> treatment
 [1] R R R V V V J J J V V V R R R J J J J J J R R R V V V
Levels: J R V
> levels(treatment)
[1] "J" "R" "V"
> # -------------------------
> # Run PLS-DA
> # -------------------------
> plsda_res <- plsda(
+   X = mat,
+   Y = treatment,
+   ncomp = 2
+ )
> # -------------------------
> # PLS-DA score plot
> # -------------------------
> plotIndiv(
+   plsda_res,
+   comp = c(1, 2),
+   group = treatment,
+   ind.names = FALSE,
+   ellipse = TRUE,
+   legend = TRUE,
+   title = "PLS-DA of LC-MS Metabolome"
+ )
> # -------------------------
> # Cross-validation
> # -------------------------
> set.seed(123)
> perf_plsda <- perf(
+   plsda_res,
+   validation = "Mfold",
+   folds = 3,
+   progressBar = TRUE,
+   nrepeat = 10
+ )

comp 1 
  |=====================================================================================================================| 100%
comp 2 
  |=====================================================================================================================| 100%
> # View classification error
> perf_plsda$error.rate
$overall
       max.dist centroids.dist mahalanobis.dist
comp1 0.5222222      0.4518519        0.4518519
comp2 0.2259259      0.2259259        0.2740741

$BER
       max.dist centroids.dist mahalanobis.dist
comp1 0.5222222      0.4518519        0.4518519
comp2 0.2259259      0.2259259        0.2740741
