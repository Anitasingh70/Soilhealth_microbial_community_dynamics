############################################################
# Alpha Diversity Analysis using microeco
# This script calculates alpha diversity indices from
# ASV/OTU count data using the microeco package.
############################################################

# ==========================================================
# 1. Load required libraries
# ==========================================================
library(dplyr)
library(readr)
library(microeco)
library(ggplot2)

# ==========================================================
# 2. Read input files
# ==========================================================
# ASV/OTU abundance table
# Rows = ASVs, Columns = Samples
asv <- read.csv(
  "/home/student7/Documents/AnitaSingh/OTU.csv",
  row.names = 1,
  check.names = FALSE
)

# Sample metadata
# Rows = Samples, Columns = experimental variables
meta <- read.csv(
  "/home/student7/Documents/AnitaSingh/metadata.csv",
  row.names = 1,
  check.names = FALSE
)

# Taxonomy table
# Rows = ASVs, Columns = taxonomic ranks
tax <- read.csv(
  "/home/student7/Documents/AnitaSingh/ASV plus taxonomy.csv",
  row.names = 1,
  check.names = FALSE
)

# ==========================================================
# 3. Basic sanity checks
# ==========================================================
cat("ASV table dimensions:", dim(asv), "\n")
cat("Metadata dimensions:", dim(meta), "\n")
cat("Taxonomy dimensions:", dim(tax), "\n")

# Check if sample names match between ASV table and metadata
setdiff(colnames(asv), rownames(meta))   # should return character(0)
setdiff(rownames(meta), colnames(asv))   # should return character(0)

# Check if ASV IDs match between ASV table and taxonomy
setdiff(rownames(asv), rownames(tax))    # should return character(0)
setdiff(rownames(tax), rownames(asv))    # should return character(0)

# ==========================================================
# 4. Clean metadata column names
# ==========================================================
# Replace spaces with underscores (required by microeco)
colnames(meta) <- gsub(" ", "_", colnames(meta))
colnames(meta)
# Expected: Soiltype, Treatment, Replicate

# ==========================================================
# 5. Create microtable object
# ==========================================================
mt <- microtable$new(
  otu_table    = asv,
  tax_table    = tax,
  sample_table = meta
)

# ==========================================================
# 6. Calculate alpha diversity indices
# ==========================================================
# Calculate alpha diversity metrics
mt$cal_alphadiv()

# Inspect calculated alpha diversity table
head(mt$alpha_diversity)

# ==========================================================
# 7. Create trans_alpha object for plotting & statistics
# ==========================================================
t_alpha <- trans_alpha$new(dataset = mt)

# Inspect long-format alpha diversity data
head(t_alpha$data_alpha)

# Structure of t_alpha$data_alpha:
# Sample | Measure | Value | Soiltype | Treatment | Replicate

# ==========================================================
# 8. Export alpha diversity results
# ==========================================================
# Save full alpha diversity table
write.csv(
  mt$alpha_diversity,
  file = "alpha_diversity_indices.csv",
  row.names = TRUE
)



