## ------------------------------Cladogram-----------------------
## Create microtable object for community analysis
## ------------------------------

library(dplyr)
library(readr)
library(microeco)
library(ggplot2)
library(ggrepel)

## ------------------------------
## 1. Read your files
## ------------------------------
asv <- read.csv(
  "/home/student7/Documents/AnitaSingh/OTU.csv",
  row.names = 1, check.names = FALSE
)

meta <- read.csv(
  "/home/student7/Documents/AnitaSingh/metadata.csv",
  row.names = 1, check.names = FALSE
)

tax <- read.csv(
  "/home/student7/Downloads/LefseTaxo.csv",
  row.names = 1, check.names = FALSE
)

## ------------------------------
## 2. Dimension check
## ------------------------------
cat("ASV table:", dim(asv), "\n")
cat("Metadata:", dim(meta), "\n")
cat("Taxonomy:", dim(tax), "\n")

## ------------------------------
## 3. Preview
## ------------------------------
head(asv[,1:6])
head(meta)
head(tax)

## ------------------------------
## 4. Check sample matching
## ------------------------------
cat("Samples in ASV not in metadata:\n")
print(setdiff(colnames(asv), rownames(meta)))

cat("Samples in metadata not in ASV:\n")
print(setdiff(rownames(meta), colnames(asv)))

## ------------------------------
## 5. Check taxonomy matching
## ------------------------------
cat("Taxa in ASV not in taxonomy:\n")
print(setdiff(rownames(asv), rownames(tax)))

cat("Taxa in taxonomy not in ASV:\n")
print(setdiff(rownames(tax), rownames(asv)))

## ------------------------------
## 6. Clean metadata names
## ------------------------------
colnames(meta) <- gsub(" ", "_", colnames(meta))
print(colnames(meta))

## ------------------------------
## 7. Create microtable object
## ------------------------------
mt <- microtable$new(
  otu_table = asv,
  tax_table = tax,
  sample_table = meta
)

mt$tidy_dataset()
mt$cal_abund()

names(mt$taxa_abund)

## ------------------------------
## 8. LEfSe with FDR = 0.05
## ------------------------------

mt$sample_table$Soil_Treat <- paste(
  mt$sample_table$Soil_type,
  mt$sample_table$Treatment,
  sep = "_"
)

t_lefse_combo <- trans_diff$new(
  dataset = mt,
  method = "lefse",
  group = "Soil_Treat",
  alpha = 0.05,
  p_adjust_method = "fdr"
)

## ------------------------------
## 9. Cladogram
## ------------------------------
p_cladogram_combo <- t_lefse_combo$plot_diff_cladogram(
  use_taxa_num = 500,
  use_feature_num = 70,
  clade_label_level = 5,
  group_order = c("C_R", "C_V", "O_R", "O_J", "O_V", "N_R", "N_J", "N_V")
)

print(p_cladogram_combo)

# Your desired class-level labels
my_class_labels <- c(
  "c__Gammaproteobacteria",
  "c__Rubrobacteria",
  "c__Limnochordia",
  "c__Acidobacteriae",
  "c__AKAU4049",
  "p__Chloroflexota"     # optional if already visible
)

# Plot cladogram with forced labels
p_cladogram_combo <- t_lefse_combo$plot_diff_cladogram(
  use_taxa_num = 500,
  use_feature_num = 70,
  select_show_labels = my_class_labels,     # <-- KEY LINE
  group_order = c("C_R", "C_V", "O_R", "O_J", "O_V", "N_R", "N_J", "N_V")
)

print(p_cladogram_combo)

ggsave(
  filename = "p_cladogram_combo.png",
  plot = p_cladogram_combo,
  width = 25,
  height = 15,
  dpi = 600
)














