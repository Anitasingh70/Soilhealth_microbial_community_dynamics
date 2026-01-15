################################################################################
# RDA (dbRDA) of Genus-Level Relative Abundance with Significant Environment Vectors
################################################################################

# -------------------- Load Libraries --------------------
library(vegan)
library(dplyr)
library(ggplot2)
library(grid)
library(ggrepel)
library(tibble)

# -------------------- File Paths --------------------
asv_path  <- "/home/student7/Documents/AnitaSingh/ASV plus taxonomy.csv"
meta_path <- "/home/student7/Downloads/soilmetadata.csv"

# -------------------- Load Data --------------------
otu_tab  <- read.csv(asv_path, row.names = 1)
meta_tab <- read.csv(meta_path, row.names = 1)

# -------------------- Separate Taxonomy --------------------
tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
tax_tab  <- otu_tab[, tax_cols]

# Keep only OTU count columns
otu_only <- otu_tab[, !(colnames(otu_tab) %in% tax_cols)]

# -------------------- Aggregate OTUs to Genus Level --------------------
otu_only$Genus <- tax_tab$Genus

genus_abund <- otu_only %>%
  group_by(Genus) %>%
  summarise(across(where(is.numeric), sum)) %>%
  column_to_rownames("Genus")

# -------------------- Transpose so samples are rows --------------------
genus_abund_t <- t(genus_abund)

# -------------------- Match Metadata to Samples --------------------
meta_tab <- meta_tab[rownames(genus_abund_t), ]

# -------------------- Convert to Relative Abundance --------------------
genus_rel <- decostand(genus_abund_t, method = "total")

# -------------------- Verify Normalisation --------------------
rowSums(genus_rel)
#T1R1 T1R2 T1R3 T1R4 T2R1 T2R2 T2R3 T2R4 T3R1 T3R2 T3R3 T3R4 T4R1 T4R2 T4R3 T4R4 T5R1 T5R2 T5R3 T5R4 T6R1 T6R2 T6R3 
#   1    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1 
#T6R4 T7R1 T7R2 T7R3 T7R4 T8R1 T8R2 T8R3 T8R4 T9R1 T9R2 T9R3 T9R4 
#   1    1    1    1    1    1    1    1    1    1    1    1    1 

summary(rowSums(genus_rel))
# Min. 1st Qu. Median Mean 3rd Qu. Max. 
# 1    1       1      1     1       1 

summary(rowSums(genus_abund_t))
# Min.  1st Qu. Median  Mean   3rd Qu.  Max. 
# 28480 41091  50977   49557   54333    76832 

# -------------------- Run Distance-based RDA (dbRDA) --------------------
rda_obj <- capscale(
  genus_rel ~ pH + EC + ORP + Fe + AP + NitrateN + AmmoniaN +
    TotalN + SOC + Dehydrogenase + Phosphatase + Urease,
  data = meta_tab,
  distance = "bray"
)

# -------------------- Full RDA Summary --------------------
summary(rda_obj)
#Call:
#capscale(formula = genus_rel ~ pH + EC + ORP + Fe + AP + NitrateN +      AmmoniaN + TotalN + SOC + Dehydrogenase + Phosphatase + Urease,      data = meta_tab, distance = "bray") 

#Partitioning of squared Bray distance:
#              Inertia Proportion
#Total          1.5896     1.0000
#Constrained    0.7501     0.4719
#Unconstrained  0.8395     0.5281

#Eigenvalues, and their contribution to the squared Bray distance 

#Importance of components:
#                        CAP1   CAP2   CAP3    CAP4    CAP5    CAP6    CAP7    CAP8    CAP9    CAP10    CAP11    CAP12
#Eigenvalue            0.2357 0.1270 0.1065 0.08511 0.06444 0.03172 0.02617 0.01964 0.01777 0.013695 0.012561 0.009778
#Proportion Explained  0.1483 0.0799 0.0670 0.05354 0.04054 0.01995 0.01646 0.01236 0.01118 0.008615 0.007902 0.006151
#Cumulative Proportion 0.1483 0.2282 0.2952 0.34871 0.38925 0.40920 0.42566 0.43802 0.44920 0.457813 0.465714 0.471866
#                        MDS1    MDS2    MDS3    MDS4    MDS5    MDS6   MDS7    MDS8    MDS9   MDS10   MDS11   MDS12
#Eigenvalue            0.1845 0.14951 0.09515 0.06277 0.04567 0.03893 0.0310 0.02693 0.02322 0.02163 0.01993 0.01815
#Proportion Explained  0.1161 0.09406 0.05986 0.03949 0.02873 0.02449 0.0195 0.01694 0.01461 0.01360 0.01254 0.01142
#Cumulative Proportion 0.5880 0.68201 0.74187 0.78135 0.81009 0.83458 0.8541 0.87102 0.88563 0.89923 0.91177 0.92318
#                        MDS13   MDS14    MDS15    MDS16    MDS17    MDS18    MDS19    MDS20    MDS21    MDS22
#Eigenvalue            0.01720 0.01632 0.014982 0.013928 0.012819 0.010972 0.009776 0.007609 0.006495 0.006289
#Proportion Explained  0.01082 0.01027 0.009425 0.008762 0.008064 0.006902 0.006150 0.004787 0.004086 0.003956
#Cumulative Proportion 0.93401 0.94428 0.953702 0.962463 0.970528 0.977430 0.983580 0.988367 0.992453 0.996409
#                         MDS23
#Eigenvalue            0.005709
#Proportion Explained  0.003591
#Cumulative Proportion 1.000000

#Accumulated constrained eigenvalues
#Importance of components:
#                        CAP1   CAP2   CAP3    CAP4    CAP5    CAP6    CAP7    CAP8    CAP9   CAP10   CAP11    CAP12
#Eigenvalue            0.2357 0.1270 0.1065 0.08511 0.06444 0.03172 0.02617 0.01964 0.01777 0.01369 0.01256 0.009778
#Proportion Explained  0.3142 0.1693 0.1420 0.11346 0.08590 0.04228 0.03488 0.02619 0.02370 0.01826 0.01675 0.013036
#Cumulative Proportion 0.3142 0.4836 0.6255 0.73900 0.82491 0.86719 0.90207 0.92826 0.95196 0.97022 0.98696 1.000000

# -------------------- Importance of Constrained Components --------------------
summary(rda_obj)$cont$importance
#Importance of components:
#                        CAP1   CAP2   CAP3    CAP4    CAP5    CAP6    CAP7    CAP8    CAP9    CAP10    CAP11    CAP12
#Eigenvalue            0.2357 0.1270 0.1065 0.08511 0.06444 0.03172 0.02617 0.01964 0.01777 0.013695 0.012561 0.009778
#Proportion Explained  0.1483 0.0799 0.0670 0.05354 0.04054 0.01995 0.01646 0.01236 0.01118 0.008615 0.007902 0.006151
#Cumulative Proportion 0.1483 0.2282 0.2952 0.34871 0.38925 0.40920 0.42566 0.43802 0.44920 0.457813 0.465714 0.471866
#                        MDS1    MDS2    MDS3    MDS4    MDS5    MDS6   MDS7    MDS8    MDS9   MDS10   MDS11   MDS12
#Eigenvalue            0.1845 0.14951 0.09515 0.06277 0.04567 0.03893 0.0310 0.02693 0.02322 0.02163 0.01993 0.01815
#Proportion Explained  0.1161 0.09406 0.05986 0.03949 0.02873 0.02449 0.0195 0.01694 0.01461 0.01360 0.01254 0.01142
#Cumulative Proportion 0.5880 0.68201 0.74187 0.78135 0.81009 0.83458 0.8541 0.87102 0.88563 0.89923 0.91177 0.92318
#                        MDS13   MDS14    MDS15    MDS16    MDS17    MDS18    MDS19    MDS20    MDS21    MDS22
#Eigenvalue            0.01720 0.01632 0.014982 0.013928 0.012819 0.010972 0.009776 0.007609 0.006495 0.006289
#Proportion Explained  0.01082 0.01027 0.009425 0.008762 0.008064 0.006902 0.006150 0.004787 0.004086 0.003956
#Cumulative Proportion 0.93401 0.94428 0.953702 0.962463 0.970528 0.977430 0.983580 0.988367 0.992453 0.996409
#                         MDS23
#Eigenvalue            0.005709
#Proportion Explained  0.003591
#Cumulative Proportion 1.000000

# -------------------- envfit: Significance of Environmental Variables --------------------
envfit_res <- envfit(
  rda_obj,
  meta_tab[, c("pH", "EC", "ORP", "Fe", "AP",
               "NitrateN", "AmmoniaN", "TotalN",
               "SOC", "Dehydrogenase",
               "Phosphatase", "Urease")],
  permutations = 999
)

head(envfit_res)
#$vectors
#                  CAP1     CAP2     r2 Pr(>r)    
#pH             0.87135  0.49067 0.1835  0.029 *  
#EC            -0.39581 -0.91833 0.0233  0.733    
#ORP           -0.89327 -0.44953 0.1068  0.141    
#Fe            -0.47898  0.87783 0.0062  0.974    
#AP            -0.25752  0.96627 0.6383  0.001 ***
#NitrateN       0.81584 -0.57827 0.0173  0.728    
#AmmoniaN       0.54213  0.84030 0.0614  0.295    
#TotalN         0.11981 -0.99280 0.0120  0.812    
#SOC           -0.93134  0.36415 0.4651  0.001 ***
#Dehydrogenase -0.38744  0.92190 0.3963  0.001 ** 
#Phosphatase   -0.78082  0.62476 0.5155  0.001 ***
#Urease        -0.01192 -0.99993 0.1644  0.055 .  
#---
#Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#Permutation: free
#Number of permutations: 999

#$factors
#NULL

#$na.action
#function (object, ...) 
#UseMethod("na.action")
#<bytecode: 0x560dbac33298>
#<environment: namespace:stats>

# -------------------- Extract Only Significant Variables --------------------
sig_env <- as.data.frame(scores(envfit_res, display = "vectors"))
sig_env$pval <- envfit_res$vectors$pvals
sig_env <- sig_env[sig_env$pval < 0.05, ]
sig_env$Variable <- rownames(sig_env)

# -------------------- Extract Site & Species Scores --------------------
site_scores <- scores(rda_obj, display = "sites")
spec_scores <- scores(rda_obj, display = "species")

# -------------------- Select Top 15 Genera by Variance --------------------
top_genera <- names(sort(apply(genus_abund, 1, var), decreasing = TRUE))[1:15]
spec_scores_top <- spec_scores[rownames(spec_scores) %in% top_genera, ]

# -------------------- Prepare Dataframes --------------------
site_df <- as.data.frame(site_scores) %>% cbind(meta_tab)

spec_df <- as.data.frame(spec_scores_top) %>%
  mutate(Genus = rownames(spec_scores_top))

# -------------------- Variance Explained by RDA1 & RDA2 --------------------
rda_var <- summary(rda_obj)$concont$importance[2, 1:2] * 100
rda1_var <- round(rda_var[1], 1)
rda2_var <- round(rda_var[2], 1)


# -------------------- RDA Plot --------------------
ggplot(site_df, aes(x = CAP1, y = CAP2,
                    color = Soiltype,
                    shape = Treatment)) +
  
  # Sample points
  geom_point(size = 3, alpha = 0.9) +
  
  # -------------------- Genus arrows --------------------
geom_segment(
  data = spec_df,
  aes(x = 0, y = 0, xend = CAP1, yend = CAP2),
  arrow = arrow(length = unit(0.35, "cm")),
  color = "black",
  linewidth = 0.6,
  inherit.aes = FALSE
) +
  
  geom_text_repel(
    data = spec_df,
    aes(x = CAP1 * 1.1, y = CAP2 * 1.1, label = Genus),
    size = 5,
    fontface = "bold",
    color = "black",
    max.overlaps = 100,
    box.padding = 0.5,
    segment.color = NA,
    inherit.aes = FALSE   # 🔑 FIX
  ) +
  
  # -------------------- Significant environmental vectors --------------------
geom_segment(
  data = sig_env,
  aes(x = 0, y = 0, xend = CAP1, yend = CAP2),
  arrow = arrow(length = unit(0.35, "cm")),
  color = "blue",
  linewidth = 0.6,
  inherit.aes = FALSE
) +
  
  geom_text_repel(
    data = sig_env,
    aes(x = CAP1 * 1.1, y = CAP2 * 1.1, label = Variable),
    size = 5,
    fontface = "bold",
    color = "blue",
    max.overlaps = 100,
    box.padding = 0.5,
    segment.color = NA,
    inherit.aes = FALSE   # 🔑 FIX
  ) +
  
  theme_bw(base_size = 14) +
  labs(
    x = paste0("RDA1 (", rda1_var, "%)"),
    y = paste0("RDA2 (", rda2_var, "%)")
  ) +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text  = element_text(size = 12, face = "bold")
  )



# -------------------- Save Plot --------------------
ggsave(
  filename = "/home/student7/Documents/AnitaSingh/RDAplot.png",
  plot = last_plot(),
  width = 15,
  height = 10,
  dpi = 600
)

#######################################################################
# End of Script
#######################################################################






