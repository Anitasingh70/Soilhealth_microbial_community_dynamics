############################################################
# Alpha Diversity Analysis using microeco
# This script calculates alpha diversity indices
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
  "/home/student7/Documents/AnitaSingh/Taxonomy.csv",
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

# ==========================================================
# 9. Calculate mean and standard error of alpha diversity 
# ==========================================================
alpha <- read.csv(
  "/home/student7/Documents/AnitaSingh/alpha_diversity_indices.csv",
  row.names = 1,
  check.names = FALSE
)
head(alpha)

alpha$Group_main <- sub("_[0-9]+$", "", alpha$Group)
head(alpha[, c("Group", "Group_main")])

se <- function(x) {
  sd(x, na.rm = TRUE) / sqrt(length(na.omit(x)))
}
library(dplyr)

alpha_summary <- alpha %>%
  group_by(Group_main) %>%
  summarise(
    across(
      c(Observed, Chao1, ACE, Shannon, Simpson, InvSimpson, Fisher, Pielou),
      list(
        mean = ~mean(.x, na.rm = TRUE),
        se   = ~sd(.x, na.rm = TRUE) / sqrt(n())
      ),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )
View(alpha_summary)

# ==========================================================
# 10. Export the alpha summary results
# ==========================================================
write.csv(
  alpha_summary,
  "alpha_diversity_mean_SE.csv",
  row.names = FALSE
)
