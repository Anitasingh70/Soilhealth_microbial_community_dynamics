# ============================================================
# Bray-Curtis based dendrogram 
# ============================================================

# ------------------------------
# Load libraries
# ------------------------------
library(vegan)
library(ggplot2)
library(ggdendro)
library(ggh4x)

# ------------------------------
# 1. Read data
# ------------------------------
tax <- read.csv(
  "Figure 2/2b/Raw file/ASVtaxonomy relative abundance.csv",
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Ensure column names are clean
colnames(tax) <- trimws(colnames(tax))

# ------------------------------
# 2. Aggregate ASVs to Class level
# ------------------------------
# Identify sample columns (contain "_")
sample_cols <- grep("_", colnames(tax), value = TRUE)

# Aggregate using base R (sum all ASVs in the same Class)
tax_class <- aggregate(tax[, sample_cols], by = list(Class = tax$Class), FUN = sum)

# Set rownames as Class
rownames(tax_class) <- tax_class$Class
tax_class$Class <- NULL

# ------------------------------
# 3. Compute mean of 4 replicates for 9 groups
# ------------------------------
groups <- c("C_R","C_V","C_J","O_R","O_V","O_J","N_R","N_V","N_J")

group_means <- sapply(groups, function(g) {
  cols <- grep(paste0("^", g), colnames(tax_class))
  rowMeans(tax_class[, cols], na.rm = TRUE)
})
group_means <- as.data.frame(group_means)

# ------------------------------
# 4. Keep Top 30 Classes + Others
# ------------------------------
top30 <- names(sort(rowSums(group_means), decreasing = TRUE))[1:30]
top30_df <- group_means[top30, ]
others_df <- group_means[!rownames(group_means) %in% top30, ]
others_sum <- colSums(others_df)
top30_df <- rbind(top30_df, Others = others_sum)

# ------------------------------
# 5. Transpose for Bray-Curtis (samples × taxa)
# ------------------------------
otu_mat <- t(top30_df)

# ------------------------------
# 6. Bray-Curtis dissimilarity
# ------------------------------
bc_dist <- vegdist(otu_mat, method = "bray")

# ------------------------------
# 7. Hierarchical clustering
# ------------------------------
hc <- hclust(bc_dist, method = "average")

# ------------------------------
# 8. Plot vertical dendrogram
# ------------------------------
dend <- as.dendrogram(hc)
ddata <- dendro_data(dend, type = "rectangle")

ggplot(segment(ddata)) +
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend), 
               linewidth = 0.7) +
  geom_text(data = label(ddata), aes(x = x, y = 0, label = label),
            angle = 90, hjust = 1, size = 4) +
  theme_minimal() +
  labs(title="Bray-Curtis Dendrogram (Top30 Classes)", 
       y="Bray-Curtis distance", x="") +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank())



# Taxonomic bar plot at "Class" level
# ------------------------------
# Load required libraries
# ------------------------------
library(dplyr)
library(readr)
library(microeco)
library(ggplot2)

# ------------------------------
# 1. Read input files
# ------------------------------
asv <- read.csv("Figure 2/2b/Raw file/OTU.csv",
                row.names = 1, check.names = FALSE)

meta <- read.csv("Figure 2/2b/Raw file/metadata.csv",
                 row.names = 1, check.names = FALSE)

tax <- read.csv("Figure 2/2b/Raw file/ASV plus taxonomy.csv",
                row.names = 1, check.names = FALSE)

# ------------------------------
# 2. Quick checks: dimensions
# ------------------------------
cat("ASV table:", dim(asv), "\n")
cat("Metadata:", dim(meta), "\n")
cat("Taxonomy:", dim(tax), "\n")

# Preview ASV and metadata
head(asv[, 1:6])
head(meta)
head(tax)

# ------------------------------
# 3. Check sample name consistency
# ------------------------------
cat("Samples in ASV not in metadata:\n")
print(setdiff(colnames(asv), rownames(meta)))

cat("Samples in metadata not in ASV:\n")
print(setdiff(rownames(meta), colnames(asv)))

# ------------------------------
# 4. Check taxonomy alignment
# ------------------------------
cat("Taxa in ASV not in taxonomy:\n")
print(setdiff(rownames(asv), rownames(tax)))

cat("Taxa in taxonomy not in ASV:\n")
print(setdiff(rownames(tax), rownames(asv)))

# ------------------------------
# 5. Clean metadata column names
# ------------------------------
colnames(meta) <- gsub(" ", "_", colnames(meta))  # Replace spaces with "_"
print(colnames(meta))  # Should be Soiltype, Treatment, Replicate

# ------------------------------
# 5b. Create group-level data (mean of replicates)
# ------------------------------
# Create group column (Soiltype × Treatment)
meta$Group <- paste(meta$Soiltype, meta$Treatment, sep = "_")

# Aggregate ASV table by group
asv_group <- t(asv) %>%                   # transpose: samples → rows
  as.data.frame() %>%
  mutate(Group = meta$Group) %>%
  group_by(Group) %>%
  summarise(across(everything(), mean)) %>%  # mean per ASV
  column_to_rownames("Group") %>%
  t() %>% as.data.frame()                     # transpose back: taxa → rows

# Create group-level metadata
meta_group <- meta %>%
  group_by(Group, Soiltype, Treatment) %>%
  summarise() %>%   # one row per group
  as.data.frame() %>%
  column_to_rownames("Group")

# ------------------------------
# 6. Create microeco microtable object
# ------------------------------
mt <- microtable$new(
  otu_table = asv_group,
  tax_table = tax,
  sample_table = meta_group
)

# Clean dataset & calculate relative abundances
mt$tidy_dataset()
mt$cal_abund()

# ------------------------------
# 7. Transform abundances at Class level (Top 30)
# ------------------------------
t_class <- trans_abund$new(
  dataset = mt,
  taxrank = "Class",
  ntaxa = 30
)

# ------------------------------
# 8. Generate barplot (facet: Soiltype × Treatment)
# ------------------------------
bar_class <- t_class$plot_bar(
  others_color = "grey70",        # Color for "Others"
  facet = c("Soiltype", "Treatment"),
  xtext_keep = TRUE,              # Show group names on x-axis
  legend_text_italic = TRUE,      # Italicize Class names
  barwidth = 0.9
)

# ------------------------------
# 9. Add styling & black borders for clarity
# ------------------------------
bar_class <- bar_class +
  geom_bar(
    stat = "identity",
    position = "stack",
    color = "black",             # Border color
    linewidth = 0.2
  ) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    axis.text.x = element_text(color = "black", face = "bold", size = 12, angle = 45, hjust = 1),
    axis.text.y = element_text(color = "black", face = "bold", size = 12),
    axis.title.x = element_text(color = "black", face = "bold", size = 14),
    axis.title.y = element_text(color = "black", face = "bold", size = 14),
    strip.text = element_text(color = "black", face = "bold", size = 13),
    legend.text = element_text(color = "black", face = "bold.italic", size = 12),
    legend.title = element_text(color = "black", face = "bold", size = 13)
  ) +
  labs(fill = "Class") +
  guides(fill = guide_legend(ncol = 1))  # Legend in one column

# ------------------------------
# 10. Print barplot
# ------------------------------
print(bar_class)

# ------------------------------
# 11. Save figure
# ------------------------------
ggsave(
  filename = "Figures/2b_Class_Relative_Abundance_GroupMean_Top30.png",
  plot = bar_class,
  width = 12,          # in inches
  height = 9,
  dpi = 600
)
#######################################################################
# End of Script
#######################################################################
