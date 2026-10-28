############################################################
# Figure 2: LEfSe cladogram (A) and genus relative-abundance bubble plot (B)
############################################################

# ==========================================================
# 1. Load libraries
# ==========================================================

library(dplyr)
library(ggplot2)
library(microeco)
library(ape)
library(ggtree)
library(ggtreeExtra)
library(grid)
library(geomtextpath)
library(tidyr)
library(cowplot)

dir.create("figures", recursive = TRUE, showWarnings = FALSE)
dir.create("tables",  recursive = TRUE, showWarnings = FALSE)

set.seed(123)

# ==========================================================
# 2. Figure and analysis settings
# ==========================================================

# Soil type x treatment order
group_order <- c("C_R", "C_J", "C_V",
                 "N_R", "N_J", "N_V",
                 "O_R", "O_J", "O_V")

# Colours for significant LEfSe taxa
group_colors <- c("C_R" = "#1F78B4",
                  "C_J" = "#1B9E77",
                  "C_V" = "#D95F02",
                  "N_R" = "#A6761D",
                  "N_J" = "#E6AB02",
                  "N_V" = "#666666",
                  "O_R" = "#E7298A",
                  "O_J" = "#7570B3",
                  "O_V" = "#66A61E")

# LEfSe significance thresholds
lefse_alpha         <- 0.05
lefse_lda_threshold <- 2.0
lefse_boots         <- 30

# Tree density
# Set Inf to include all genera
max_background_genera <- Inf

# Tree formatting
branch_linewidth     <- 0.28
sig_point_size       <- 3.5
cladogram_open_angle <- 10

# Phylum ring formatting
phylum_ring_width  <- 0.25
phylum_ring_offset <- 0.015
phylum_ring_border <- 0.12
phylum_tile_width  <- 0.8
phylum_tile_height <- 0.98

# Figure dimensions
fig_width  <- 16
fig_height <- 14

# Legend formatting
font_legend_title <- 22
font_legend_text  <- 18

# External phylum labels (if displayed)
phylum_label_size <- 5

# Taxonomic rank labels for Figure.
show_rank_labels <- TRUE
rank_label_ranks <- c("Phylum", "Class", "Order", "Family", "Genus")
rank_label_text  <- c(Phylum = "Phylum", Class  = "Class", Order  = "Order",
                     Family  = "Family", Genus  = "Genus")
rank_label_size  <- 4.5
rank_label_angle_offset <- 2

# Figure 2b bubble plot settings
bubble_width   <- 24
bubble_height  <- 17
bubble_columns <- 3

# ==========================================================
# 3. Helper functions
# ==========================================================

# Clean taxonomy while preserving rank prefixes
clean_taxon <- function(x, prefix) {
  
  x <- trimws(as.character(x))
  x[is.na(x)] <- ""
  
  # Remove any existing rank prefix
  x <- sub("^[a-zA-Z]__", "", x)
  
  missing <- x == "" |
    tolower(x) %in% c("na",
                      "unknown",
                      "unassigned",
                      "unclassified")
  
  x[missing] <- "unclassified"
  
  paste0(prefix, x)
}


# Create complete lineage paths for each taxonomic rank
make_paths <- function(tax_df, levels) {
  
  out <- vector("list", length(levels))
  
  names(out) <- levels
  
  for (i in seq_along(levels)) {
    
    out[[i]] <- apply(tax_df[ , seq_len(i), drop = FALSE],
                      1, paste, collapse = "|")
  }
  
  as.data.frame(out,
                stringsAsFactors = FALSE,
                check.names = FALSE)
}


# Extract one taxonomic rank from a lineage
extract_rank_from_path <- function(path, prefix) {
  
  parts <- strsplit(path, "\\|")[[1]]
  
  hit <- grep(paste0("^", prefix), parts, value = TRUE)
  
  if (length(hit) == 0) {
    return(NA_character_)
  }
  
  sub(paste0("^", prefix), "", hit[1])
}


# Match a LEfSe feature to a unique node
# Prefer full-lineage matches; never guess ambiguous names.
match_taxon_to_path <- function(feature, nodes_df) {
  
  feature <- trimws(as.character(feature))
  
  # Direct full-path match
  hit <- which(nodes_df$Path == feature)
  
  if (length(hit) == 1) {
    return(nodes_df$Path[hit])
  }
  
  # Match a lineage after removing spaces around separators
  standard_feature <- gsub("\\s*\\|\\s*", "|", feature)
  
  # Microeco may express lineages using semicolons
  standard_feature <- gsub("\\s*;\\s*", "|", standard_feature)
  
  # Full-lineage matching
  hit <- which(nodes_df$Path == standard_feature)
  
  if (length(hit) == 1) {
    return(nodes_df$Path[hit])
  }
  
  # Suffix-lineage match, only if unique
  hit <- which(endsWith(nodes_df$Path, paste0("|", standard_feature)))
  
  if (length(hit) == 1) {
    return(nodes_df$Path[hit])
  }
  
  # Short taxonomic name
  last_name <- sub("^.*\\|", "", standard_feature)
  
  hit <- which(nodes_df$Short == last_name)
  
  if (length(hit) == 1) {
    return(nodes_df$Path[hit])
  }
  
  # Ambiguous or unmatched
  NA_character_
}

# ==========================================================
# 4. Read metadata
# ==========================================================

meta <- read.csv("data/meta.csv",
                 check.names = FALSE,
                 stringsAsFactors = FALSE)

required_meta <- c("Code",
                   "Soiltype",
                   "Treatment")

stopifnot(all(required_meta %in% colnames(meta)))

meta <- meta %>%
  dplyr::mutate(Code = trimws(Code),
                Soiltype = trimws(Soiltype),
                Treatment = trimws(Treatment),
                Soil_Treat = paste(Soiltype, Treatment, sep = "_"))

if (anyNA(meta$Code) ||
    anyDuplicated(meta$Code)) {
  stop("Missing or duplicate sample codes.")
}

if (!all(meta$Soil_Treat %in% group_order)) {
  stop("Unexpected Soiltype/Treatment combinations.")
}

meta$Soil_Treat <- factor(meta$Soil_Treat, levels = group_order)

rownames(meta) <- meta$Code

cat("\nSamples per group:\n")
print(table(meta$Soil_Treat))

# ==========================================================
# 5. Read ASV table and taxonomy
# ==========================================================

raw_16s <- read.csv("data/allthedata_16s.csv",
                    check.names = FALSE,
                    stringsAsFactors = FALSE)

# First column contains ASV identifiers
asv_ids <- as.character(raw_16s[[1]])

if (anyNA(asv_ids) ||
    anyDuplicated(asv_ids)) {
  stop("Missing or duplicate ASV identifiers.")
}

rownames(raw_16s) <- asv_ids

tax_levels <- c("Kingdom",
                "Phylum",
                "Class",
                "Order",
                "Family",
                "Genus")

stopifnot(all(tax_levels %in% colnames(raw_16s)))

# Taxonomy table
tax_original <- raw_16s[, tax_levels, drop = FALSE]

# Match samples
missing_samples <- setdiff(meta$Code, colnames(raw_16s))

if (length(missing_samples) > 0) {
  stop("Samples missing from ASV table: ", paste(missing_samples, collapse = ", "))
}

# Count table
asv <- raw_16s[, meta$Code, drop = FALSE]

asv[] <- lapply(asv, as.numeric)

if (anyNA(asv) ||
    any(as.matrix(asv) < 0)) {
  stop("Invalid ASV count values.")
}

# Remove ASVs with no reads
keep_asv <- rowSums(asv) > 0

asv <- asv[keep_asv, , drop = FALSE]

tax_original <- tax_original[keep_asv, , drop = FALSE]

# ==========================================================
# 6. Standardise taxonomy
# ==========================================================

prefixes <- c(Kingdom = "k__",
              Phylum  = "p__",
              Class   = "c__",
              Order   = "o__",
              Family  = "f__",
              Genus   = "g__")

tax <- tax_original

for (level in tax_levels) {
  
  tax[[level]] <- clean_taxon(tax[[level]], prefixes[[level]])
}

stopifnot(identical(rownames(asv), rownames(tax)))

# ==========================================================
# 7. Run LEfSe
# ==========================================================

mt <- microeco::microtable$new(otu_table = asv,
                               tax_table = tax,
                               sample_table = meta)

mt$tidy_dataset()
mt$cal_abund()

t_lefse <- microeco::trans_diff$new(dataset = mt,
                                    method = "lefse",
                                    group = "Soil_Treat",
                                    taxa_level = "all",
                                    alpha = lefse_alpha,
                                    p_adjust_method = "fdr",
                                    boots = lefse_boots)

lefse_results <- as.data.frame(t_lefse$res_diff)

required_results <- c("Taxa",
                      "Group",
                      "LDA",
                      "P.adj")

if (!all(required_results %in%
         names(lefse_results))) {
  
  stop("Unexpected LEfSe result columns: ",
       paste(names(lefse_results), collapse = ", "))
}

# Save complete results
write.csv(lefse_results,
          "tables/2_LEfSe_results_all.csv",
          row.names = FALSE)

# ==========================================================
# 8. Apply FDR and LDA thresholds
# ==========================================================

significant <- lefse_results %>%
  dplyr::mutate(Group = as.character(Group),
                LDA = as.numeric(LDA),
                P.adj = as.numeric(P.adj)) %>%
  dplyr::filter(Group %in% group_order,
                !is.na(P.adj),
                is.finite(LDA),
                P.adj < lefse_alpha,
                LDA > lefse_lda_threshold) %>%
  dplyr::mutate(Group = factor(Group, levels = group_order)) %>%
  dplyr::arrange(Group, dplyr::desc(LDA))

cat("\nSignificant taxa (FDR < 0.05; LDA > 2):", nrow(significant), "\n")  
print(significant %>%
        dplyr::count(Group, name = "N_significant", .drop = FALSE))

if (nrow(significant) == 0) {
  stop("No taxa met the specified LEfSe thresholds.")
}

# ==========================================================
# 9. Build taxonomic paths
# ==========================================================

all_paths <- make_paths(tax, tax_levels)

# All unique taxonomic nodes
nodes <- dplyr::bind_rows(
  lapply(seq_along(tax_levels), function(i) {
    
    data.frame(Path = all_paths[[i]],
               Rank = tax_levels[i],
               Rank_index = i,
               stringsAsFactors = FALSE)
  })
) %>%
  dplyr::distinct(Path, .keep_all = TRUE)

# Add root
nodes <- dplyr::bind_rows(data.frame(Path = "ROOT",
                                     Rank = "Root",
                                     Rank_index = 0,
                                     stringsAsFactors = FALSE),
                          nodes)

# Parent of each node
nodes$Parent <- ifelse(nodes$Rank_index == 0,
                       NA_character_,
                       ifelse(nodes$Rank_index == 1,
                              "ROOT",
                              sub("\\|[^|]+$", "", nodes$Path)))

# Short node names
nodes$Short <- sub("^.*\\|", "", nodes$Path)

nodes$Short[nodes$Path == "ROOT"] <- "ROOT"


# ==========================================================
# 10. Match significant taxa to taxonomy
# ==========================================================

significant$Path <- vapply(significant$Taxa,
                           match_taxon_to_path,
                           character(1),
                           nodes_df = nodes)

# Report unmatched taxa
unmatched <- significant %>%
  dplyr::filter(is.na(Path))

if (nrow(unmatched) > 0) {
  
  warning(nrow(unmatched), " significant taxa could not be mapped uniquely.")
  
  write.csv(unmatched, "tables/2_LEfSe_unmatched_taxa.csv", row.names = FALSE)
}

significant <- significant %>%
  dplyr::filter(!is.na(Path))

if (nrow(significant) == 0) {
  stop("No significant taxa mapped to the taxonomy.")
}

# ==========================================================
# 11. Select genera for the background tree
# ==========================================================

# Sum ASV reads per complete genus lineage
genus_paths <- all_paths$Genus

genus_abund <- rowsum(
  as.matrix(asv),
  group = genus_paths,
  reorder = FALSE
)

genus_totals <- sort(
  rowSums(genus_abund),
  decreasing = TRUE
)

background_genera <- names(genus_totals)

if (is.finite(max_background_genera)) {
  
  background_genera <- head(
    background_genera,
    max_background_genera
  )
}

# Retain descendants of significant taxa
sig_paths <- significant$Path

keep_genus <- vapply(unique(genus_paths),
                     function(g) {
                       
                       g %in% background_genera ||
                         any(g == sig_paths |
                               startsWith(g, paste0(sig_paths, "|")))
                     },
                     logical(1)
)

selected_genera <- unique(genus_paths)[keep_genus]

# Retain ancestors of selected genera
keep_node <- vapply(nodes$Path,
                    function(path) {
                      
                      path == "ROOT" ||
                        any(selected_genera == path |
                              startsWith(selected_genera, paste0(path, "|")))
  },
  logical(1)
)

tree_nodes <- nodes[keep_node, , drop = FALSE]

# ==========================================================
# 12. Build phylo object
# ==========================================================

# Genus-level terminal tips
tip_paths <- selected_genera

# Higher ranks are internal nodes
internal_paths <- tree_nodes$Path[!tree_nodes$Path %in% tip_paths]

# Ensure the synthetic root is the first internal node
internal_paths <- c("ROOT",
                    setdiff(internal_paths, "ROOT"))

n_tip <- length(tip_paths)

if (n_tip < 2) {
  stop("At least two genus tips are required.")
}

# Assign tip and internal node IDs
node_ids <- c(stats::setNames(seq_along(tip_paths),
                              tip_paths),
              stats::setNames(n_tip + seq_along(internal_paths),
                              internal_paths))

# Construct parent-child edges
child_paths  <- tree_nodes$Path[tree_nodes$Path != "ROOT"]
parent_paths <- tree_nodes$Parent[tree_nodes$Path != "ROOT"]

edge_matrix <- cbind(
  as.integer(node_ids[parent_paths]),
  as.integer(node_ids[child_paths])
)

if (anyNA(edge_matrix)) {
  stop("Could not construct taxonomic tree edges.")
}

# Create ape phylo object
tax_tree <- list(edge = edge_matrix,
                 tip.label = tip_paths,
                 Nnode = length(internal_paths),
                 node.label = rep("",
                                  length(internal_paths)))

class(tax_tree) <- "phylo"

tax_tree <- ape::reorder.phylo(tax_tree, order = "cladewise")

# Node IDs for annotations
tree_nodes$node <- as.integer(node_ids[tree_nodes$Path])

# ==========================================================
# 13. Prepare significant nodes
# ==========================================================

significant <- significant %>%
  dplyr::left_join(tree_nodes %>%
                     dplyr::select(Path,
                                   node,
                                   Rank),
                   by = "Path") %>%
  dplyr::filter(!is.na(node))

# Save mapped significant taxa
write.csv(significant,
          "tables/2_LEfSe_significant_taxa.csv",
          row.names = FALSE)

# ==========================================================
# 13A. Assign LEfSe colours to descendant branches
# ==========================================================

# Significant taxa are already mapped to taxonomic paths.
# Each descendant inherits its closest significant
# ancestor's group.

# Check for conflicting group assignments at one node
conflicting_nodes <- significant %>%
  dplyr::group_by(Path) %>%
  dplyr::summarise(N_groups = dplyr::n_distinct(Group),
                   .groups = "drop") %>%
  dplyr::filter(N_groups > 1)

if (nrow(conflicting_nodes) > 0) {
  stop("Some significant nodes are associated with multiple ",
       "LEfSe groups. Inspect these before colouring branches.")
}

# Assign one group per significant taxonomic path
sig_groups <- significant %>%
  dplyr::distinct(Path, Group) %>%
  dplyr::mutate(Group = as.character(Group))

# Function: find the closest significant ancestor
get_branch_group <- function(path) {
  
  # Match the node itself or any ancestor
  ancestor_matches <- which(path == sig_groups$Path |
                              startsWith(path,
                                         paste0(sig_groups$Path, "|")))
  
  if (length(ancestor_matches) == 0) {
    return("Background")
  }
  
  # Most specific significant ancestor takes precedence
  most_specific <- ancestor_matches[
    which.max(nchar(sig_groups$Path[ancestor_matches]))
  ]
  
  sig_groups$Group[most_specific]
}

# Apply to every node in the taxonomic tree
tree_nodes$BranchGroup <- vapply(tree_nodes$Path,
                                 get_branch_group,
                                 character(1))

# Associate branch groups with ggtree node IDs
branch_data <- tree_nodes %>%
  dplyr::select(node, BranchGroup)

# Count coloured nodes
cat("\nTaxonomic nodes by inherited LEfSe group:\n")

print(table(tree_nodes$BranchGroup))

# ==========================================================
# 14. Phylum colours and legend order
# ==========================================================

# Calculate total read abundance per phylum
asv_phylum <- sub("^p__", "", tax$Phylum)

phylum_abundance <- data.frame(Phylum = asv_phylum,
                               Total_reads = rowSums(asv),
                               stringsAsFactors = FALSE) %>%
  dplyr::group_by(Phylum) %>%
  dplyr::summarise(Total_reads = sum(Total_reads), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(Total_reads), Phylum)


# Identify phyla containing significant LEfSe taxa
# 'significant' was previously filtered using:
# FDR-adjusted P < 0.05 and the selected LDA threshold.

lefse_phyla <- significant %>%
  dplyr::mutate(Phylum = vapply(Path,
                                extract_rank_from_path,
                                character(1),
                                prefix = "p__")) %>%
  dplyr::filter(!is.na(Phylum),
                Phylum != "unclassified") %>%
  dplyr::distinct(Phylum) %>%
  dplyr::pull(Phylum)

# Define manual phylum legend order
# This order reflects the number of genera represented
# in the cladogram, rather than total read abundance.

phylum_order_desired <- c("Pseudomonadota",
                          "Bacillota",
                          "Actinomycetota",
                          "Bacteroidota",
                          "Chloroflexota",
                          "Acidobacteriota",
                          "Cyanobacteriota",
                          "Myxococcota",
                          "Verrucomicrobiota",
                          "Thermodesulfobacteriota",
                          "Gemmatimonadota",
                          "Spirochaetota",
                          "Rhodothermota",
                          "Other")

# Retain only the requested phyla that contain
# significant LEfSe biomarkers.

phyla_to_colour <- phylum_order_desired[phylum_order_desired %in% lefse_phyla]

# Ensure "Other" is always the final category
phylum_order <- c(setdiff(phyla_to_colour, "Other"), "Other")

# Alert if any LEfSe-containing phyla were not
# included in the requested list.
unlisted_phyla <- setdiff(lefse_phyla, phylum_order_desired)

if (length(unlisted_phyla) > 0) {
  warning("LEfSe-containing phyla not listed individually ",
          "and assigned to Other: ", paste(unlisted_phyla, collapse = ", "))
}


# Assign distinct phylum colours
# Palette consistent with the Class stacked bar chart
base_palette <- c("#1B9E77", "#D95F02", "#7570B3",
                  "#E7298A", "#66A61E", "#E6AB02",
                  "#A6761D", "#1F78B4", "#B2DF8A",
                  "#FB9A99", "#FDBF6F", "#CAB2D6",
                  "#6A3D9A")

n_real_phyla <- length(phyla_to_colour)

if (n_real_phyla > length(base_palette)) {
  stop("Not enough colours for the selected phyla.")
}

phylum_colors <- stats::setNames(
  c(base_palette[seq_len(n_real_phyla)], "#BDBDBD"), phylum_order)


# Prepare tip-level phylum assignments
tip_df <- data.frame(label = tip_paths, stringsAsFactors = FALSE) %>%
  dplyr::mutate(
    # Extract phylum from the full taxonomic lineage
    Phylum = vapply(label,
                    extract_rank_from_path,
                    character(1),
                    prefix = "p__"),
    
    # Assign unlisted phyla to Other
    Phylum = ifelse(Phylum %in% phyla_to_colour,
                    Phylum,
                    "Other"),
    
    # Preserve manual legend order
    Phylum = factor(Phylum,
                    levels = phylum_order),
    Ring = 1)

# ==========================================================
# 15. Construct cladogram with coloured descendant branches
# ==========================================================

p_tree <- ggtree::ggtree(tax_tree,
                         layout        = "fan",
                         open.angle    = cladogram_open_angle,
                         branch.length = "none",
                         linewidth     = branch_linewidth,
                         colour        = "grey70")

# Attach branch group assignments
p_tree$data <- p_tree$data %>%
  dplyr::left_join(branch_data, by = "node") %>%
  dplyr::mutate(BranchGroup = dplyr::coalesce(BranchGroup, "Background"))

# Overlay coloured branches.
# The child branch inherits the group of its
# nearest significant ancestor.
#
# Background branches remain grey.

p_tree <- p_tree +
  ggtree::geom_tree(aes(colour = BranchGroup),
                    linewidth = branch_linewidth,
                    show.legend = FALSE)


# ==========================================================
# 16. Add an outer phylum ring
# ==========================================================

p_tree <- p_tree +
  ggtreeExtra::geom_fruit(data = tip_df,
                          geom = geom_tile,
                          mapping = aes(y = label,
                                        x = Ring,
                                        fill = Phylum),
                          offset = phylum_ring_offset,
                          pwidth = phylum_ring_width,
                          width = phylum_tile_width,
                          height = phylum_tile_height,
                          colour = "black",
                          linewidth = phylum_ring_border) +
  scale_fill_manual(values = phylum_colors,
                    limits = phylum_order,
                    breaks = phylum_order,
                    drop = TRUE,
                    name = "Phylum")

# ==========================================================
# 17. Highlight significant LEfSe nodes
# ==========================================================

# Extract node positions
tree_coords <- p_tree$data %>%
  dplyr::select(node, x, y)

# Join significant LEfSe results to tree positions
sig_plot_df <- significant %>%
  dplyr::left_join(tree_coords, by = "node") %>%
  dplyr::filter(!is.na(x), !is.na(y))

# Ensure group ordering
sig_plot_df$Group <- factor(as.character(sig_plot_df$Group),
                            levels = group_order)

# Groups with at least one significant taxon
present_groups <- group_order[group_order %in%
                                as.character(sig_plot_df$Group)]

if (nrow(sig_plot_df) == 0) {
  stop("No significant nodes available for plotting.")
}

# Add significant node markers
p_tree <- p_tree +
  
  # Black outline behind each significant node
  geom_point(data = sig_plot_df,
             aes(x = x, y = y),
             inherit.aes = FALSE,
             shape = 16, size = sig_point_size + 1.5, colour = "black",
             show.legend = FALSE) +
  
  # Coloured node using original LEfSe group colours
  geom_point(data = sig_plot_df,
             aes(x = x, y = y, colour = Group),
             inherit.aes = FALSE,
             shape = 16, size = sig_point_size, alpha = 1,
             show.legend = TRUE) +
  
  # ONE colour scale shared by branches and nodes
  scale_colour_manual(values = c(group_colors, "Background" = "grey70"),
                      limits = c(group_order, "Background"),
                      
                      # Legend contains significant groups only
                      breaks = present_groups,
                      labels = present_groups,
                      drop = TRUE,
                      name = "Soil type × Treatment")


# ==========================================================
# 18. Final figure formatting
# ==========================================================

p_tree <- p_tree +
  theme_void() +
  theme(legend.position  = "right",
        legend.direction = "vertical",
        legend.box       = "vertical",
        legend.title = element_text(size = font_legend_title,
                                    face = "bold",
                                    colour = "black",
                                    margin = margin(b = 8)),
        legend.text = element_text(size = font_legend_text,
                                   face = "bold",
                                   colour = "black"),
        legend.key.height = grid::unit(0.65, "cm"),
        legend.key.width  = grid::unit(0.65, "cm"),
        legend.spacing.y  = grid::unit(0.3, "cm"),
        plot.margin       = margin(15, 15, 15, 15)) +
  
  guides(
    # LEfSe enriched group: retain coloured circles
    colour = guide_legend(order = 1,
                          ncol = 1,
                          title.position = "top",
                          override.aes = list(shape = 16, size = 5, alpha = 1)),
    
    # Phylum: coloured squares only, no black dots
    fill = guide_legend(order = 2,
                        ncol = 1,
                        title.position = "top",
                        override.aes = list(shape = NA, colour = NA, linewidth = 0)))

# Display before adding curved phylum labels
print(p_tree)

# ==========================================================
# 19. Add curved phylum labels for selected phyla only
# ==========================================================

label_phyla <- c("Pseudomonadota",
                 "Bacillota",
                 "Actinomycetota",
                 "Bacteroidota",
                 "Chloroflexota")

# Tip positions
tip_positions <- p_tree$data %>%
  dplyr::filter(isTip) %>%
  dplyr::select(label, y) %>%
  dplyr::left_join(tip_df %>%
                     dplyr::select(label, Phylum), by = "label") %>%
  dplyr::mutate(Phylum = as.character(Phylum)) %>%
  dplyr::arrange(y)

# Identify contiguous arcs
tip_positions <- tip_positions %>%
  dplyr::mutate(Arc_ID = cumsum(Phylum != 
                                  dplyr::lag(Phylum,
                                             default = dplyr::first(Phylum))) + 1)

phylum_arcs <- tip_positions %>%
  dplyr::group_by(Arc_ID, Phylum) %>%
  dplyr::summarise(y_min = min(y),
                   y_max = max(y),
                   N_genera = dplyr::n(),
                   .groups = "drop") %>%
  dplyr::filter(Phylum %in% label_phyla,
                Phylum != "Other")

# Find outer edge of phylum ring
built_plot <- ggplot2::ggplot_build(p_tree)

tile_layers <- Filter(
  function(d) {
    all(c("xmin", "xmax", "fill") %in% names(d))
  },
  built_plot$data
)

if (length(tile_layers) == 0) {
  stop("Could not identify the outer phylum ring.")
}

ring_outer <- max(vapply(tile_layers,
                         function(d) max(d$xmax, na.rm = TRUE),
                         numeric(1)))

# Distance of text outside the ring
label_gap    <- 0.6
label_radius <- ring_outer + label_gap

# Create curved paths for labels
phylum_label_paths <- phylum_arcs %>%
  dplyr::group_by(Arc_ID, Phylum) %>%
  dplyr::group_modify(~ data.frame(y = seq(.x$y_min[1] - 0.5,
                                           .x$y_max[1] + 0.5,
                                           length.out = 100),
                                   x = label_radius)) %>%
  dplyr::ungroup()

# Add curved text labels
p_tree <- p_tree +
  geomtextpath::geom_textpath(data = phylum_label_paths,
                              mapping = aes(x = x,
                                            y = y,
                                            group = Arc_ID,
                                            label = Phylum),
                              inherit.aes = FALSE,
                              text_only   = TRUE,
                              upright     = TRUE,
                              hjust       = 0.5,
                              size        = 6,
                              colour      = "black",
                              show.legend = FALSE)

print(p_tree)

# ==========================================================
# 19A. Annotate taxonomic ranks in the fan-layout opening
# ==========================================================

if (show_rank_labels) {
  
  # Extract actual taxonomic rank depths from plotted nodes.
  rank_depths <- tree_nodes %>%
    dplyr::filter(Rank %in% rank_label_ranks) %>%
    dplyr::select(node, Rank) %>%
    dplyr::inner_join(p_tree$data %>%
                        dplyr::select(node, x),
                      by = "node") %>%
    dplyr::group_by(Rank) %>%
    dplyr::summarise(x = stats::median(x, na.rm = TRUE), .groups = "drop")
  
  missing_ranks <- setdiff(rank_label_ranks, rank_depths$Rank)
  
  if (length(missing_ranks)) {
    stop("Missing ranks: ", paste(missing_ranks, collapse = ", "))
  }
  
  # Determine the number of tips.
  n_tips_plotted <- sum(p_tree$data$isTip, na.rm = TRUE)
  
  # Convert the opening angle to the equivalent
  # number of y-axis units.
  gap_y <- n_tips_plotted * cladogram_open_angle / (360 - cladogram_open_angle)
  
  # Position labels midway through the opening.
  # ggtree's fan layout leaves the gap across the
  # beginning/end of the circular y-axis.
  label_y <- n_tips_plotted + gap_y / 2
  
  # Optional adjustment (degrees -> y-axis units)
  label_y <- label_y + rank_label_angle_offset *
    n_tips_plotted /(360 - cladogram_open_angle)
  
  # Prepare labels.
  rank_annotations <- rank_depths %>%
    dplyr::mutate(Rank = factor(Rank, levels = rank_label_ranks),
                  Label = unname(rank_label_text[as.character(Rank)]),
                  y = label_y) %>%
    dplyr::arrange(Rank)
  
  # Add text 
  p_tree <- p_tree +
    ggplot2::geom_text(data = rank_annotations,
                       mapping = ggplot2::aes(x = x,
                                              y = y,
                                              label = Label),
                       inherit.aes = FALSE,
                       size = rank_label_size,
                       fontface = "bold",
                       colour = "black",
                       hjust = 0.5,
                       vjust = 0.5,
                       show.legend = FALSE)
}

print(p_tree)
# ==========================================================
# 20. Export
# ==========================================================

# ggsave("figures/2a_circular_cladogram_lefse.png",
#        plot   = p_tree,
#        width  = fig_width,
#        height = fig_height,
#        dpi    = 600,
#        bg     = "white",
#        limitsize = FALSE)

# ==========================================================
# 21. Identify significant genera for Figure 2b
# ==========================================================

# Reuse the SAME LEfSe results and FDR/LDA thresholds
# applied in Sections 7-10. At this point, 'significant'
# contains uniquely matched taxonomic paths and their ranks.
# No separate LEfSe results or abundance CSV is needed.

sig_genera <- significant %>%
  dplyr::filter(Rank == "Genus") %>%
  dplyr::mutate(RefGroup = as.character(Group),
                Genus = sub("^g__", "", sub("^.*\\|", "", Path)),
                Family = sub("^f__", "", sub("^.*\\|", "",
                                             sub("\\|g__[^|]+$", "", Path)))) %>%
  dplyr::arrange(factor(RefGroup, levels = group_order),
                 dplyr::desc(LDA)) %>%
  dplyr::distinct(Path, .keep_all = TRUE)

# Exclude ambiguous 'unclassified' terminal genus assignments.
# To include those lineages as distinct paths, remove this filter.
sig_genera <- sig_genera %>%
  dplyr::filter(Genus != "unclassified")

cat("\nUnique LEfSe-significant assigned genera:", nrow(sig_genera), "\n")

# If no named genera pass the thresholds, preserve Figure 2
# and skip Figure 2B with a clear message.
if (nrow(sig_genera) == 0) {
  warning("No named genus-level LEfSe biomarkers; Figure 2b was not created.")
} else {
  
  # ========================================================
  # 22. Aggregate ASV counts to genus lineage
  # ========================================================
  
  # Use the full lineage rather than Genus alone, because
  # identical genus labels can occur in different families.
  # Every sample is normalised by its TOTAL 16S read depth,
  # before averaging within experimental groups.
  
  genus_counts <- rowsum(as.matrix(asv),
                         group = all_paths$Genus,
                         reorder = FALSE)
  
  sample_depths <- colSums(as.matrix(asv))
  if (any(sample_depths <= 0)) {
    stop("Cannot calculate relative abundance: empty sample(s) found.")
  }
  
  genus_relative <- sweep(genus_counts, 2, sample_depths, FUN = "/")
  
  # Retain only LEfSe-significant genera; their parent lineage
  # is already known, so no ambiguous Genus-name joins.
  genus_relative <- genus_relative[rownames(genus_relative) %in% sig_genera$Path,
                                   , drop = FALSE]
  
  if (nrow(genus_relative) != nrow(sig_genera)) {
    missing_genus <- setdiff(sig_genera$Path, rownames(genus_relative))
    stop("Significant genus lineage(s) missing from abundance matrix: ",
         paste(missing_genus, collapse = "; "))
  }
  
  genus_long <- as.data.frame(genus_relative) %>%
    tibble::rownames_to_column("Path") %>%
    tidyr::pivot_longer(cols = -Path,
                        names_to = "Sample",
                        values_to = "RelAbundance") %>%
    dplyr::left_join(meta %>%
                       dplyr::transmute(Sample = Code,
                                        Group = as.character(Soil_Treat)),
                     by = "Sample")
  
  if (anyNA(genus_long$Group)) {
    stop("Some genus abundances have no matching sample metadata.")
  }
  
  # ========================================================
  # 23. Mean relative abundance and log2 fold change
  # ========================================================
  
  mean_genus_abundance <- genus_long %>%
    dplyr::group_by(Path, Group) %>%
    dplyr::summarise(mean_rel_abund = mean(RelAbundance),
                     n_samples = dplyr::n(),
                     .groups = "drop")
  
  # Join LEfSe genus metadata
  bubble_data <- mean_genus_abundance %>%
    dplyr::inner_join(sig_genera %>%
                        dplyr::select(Path, Genus, Family, RefGroup, LDA, P.adj),
                      by = "Path")
  
  # Calculate fold-change relative to the LEfSe-enriched group
  bubble_data <- bubble_data %>%
    dplyr::group_by(Path) %>%
    dplyr::mutate(ref_mean = mean_rel_abund[Group == RefGroup][1],
                  fold_change = dplyr::if_else(
                    is.finite(ref_mean) & ref_mean > 0,
                    mean_rel_abund / ref_mean,
                    NA_real_)) %>%
    dplyr::ungroup()
  
  # --------------------------------------------------------
  # Create display labels
  # --------------------------------------------------------
  
  duplicate_genus_names <- sig_genera$Genus[
    duplicated(sig_genera$Genus) |
      duplicated(sig_genera$Genus, fromLast = TRUE)]
  
  bubble_data <- bubble_data %>%
    dplyr::mutate(GenusLabel = ifelse(Genus %in% duplicate_genus_names,
                                      paste0(Genus, " (", Family, ")"),
                                      Genus),
                  Group = factor(Group, levels = group_order),
                  RefGroup = factor(RefGroup, levels = group_order))
  duplicate_labels <- bubble_data %>%
    dplyr::distinct(Path, GenusLabel) %>%
    dplyr::count(GenusLabel) %>%
    dplyr::filter(n > 1) %>%
    dplyr::pull(GenusLabel)
  
  if (length(duplicate_labels) > 0) {
    bubble_data <- bubble_data %>%
      dplyr::mutate(GenusLabel = ifelse(GenusLabel %in% duplicate_labels,
                                        paste0(GenusLabel, " [", Path, "]"),
                                        GenusLabel))
  }
  
  # Order genera by enriched group, then LDA
  genus_label_order <- bubble_data %>%
    dplyr::distinct(Path, GenusLabel, RefGroup, LDA) %>%
    dplyr::arrange(RefGroup, dplyr::desc(LDA)) %>%
    dplyr::pull(GenusLabel)
  
  bubble_data$GenusLabel <- factor(bubble_data$GenusLabel,
                                   levels = rev(unique(genus_label_order)))
  
  # Save underlying data
  utils::write.csv(bubble_data, "tables/2b_LEfSe_genus_foldchange_data.csv",
                   row.names = FALSE)
  
  # ========================================================
  # 24. Plot Figure 2b: 3 x 3 panels, legend in C_J space
  # ========================================================
  
  if (!requireNamespace("cowplot", quietly = TRUE)) {
    stop("Install the 'cowplot' package to assemble Figure 2b.")
  }
  
  plot_groups <- group_order[group_order != "C_J"]
  
  # Global scales across all panels
  finite_fc <- bubble_data$fold_change[is.finite(bubble_data$fold_change)]
  
  if (length(finite_fc) == 0L) {
    stop("There are no finite fold-change values to plot.")
  }
  
  fc_max <- max(finite_fc)
  
  if (fc_max <= 0) fc_max <- 1
  
  common_scales <- list(ggplot2::scale_x_discrete(limits = group_order,
                                                  drop = FALSE),
                        ggplot2::scale_size_continuous(limits = c(0, fc_max),
                                                       range = c(0.8, 5),
                                                       name = "Fold-change"),
                        ggplot2::scale_colour_viridis_c(limits = c(0, fc_max),
                                                        option = "plasma",
                                                        name = "Fold-change",
                                                        guide = ggplot2::guide_colourbar(
                                                          barheight = grid::unit(5.5, "cm"),
                                                          barwidth = grid::unit(1.1, "cm"))))
  
  common_theme <- ggplot2::theme_bw(base_size = 18) +
    ggplot2::theme(panel.grid   = ggplot2::element_blank(),
                   panel.border = ggplot2::element_rect(
                     colour = "black", fill = NA, linewidth = 0.7),
                   axis.line    = ggplot2::element_blank(),
                   axis.ticks   = ggplot2::element_blank(),
                   axis.text.x  = ggplot2::element_text(
                     angle = 45, hjust = 1, face = "bold",
                     size = 15, colour = "black"),
                   axis.text.y  = ggplot2::element_text(
                     face = "bold", size = 12, colour = "black"),
                   axis.title   = ggplot2::element_blank(),
                   plot.title   = ggplot2::element_text(
                     face = "bold", size = 20, colour = "black",
                     hjust = 0.5,
                     margin = ggplot2::margin(b = 8)),
                   plot.margin  = ggplot2::margin(8, 8, 8, 8))
  
  make_bubble_base <- function(df) {
    ggplot2::ggplot(df,
                    ggplot2::aes(x = Group,
                                 y = GenusLabel,
                                 size = fold_change,
                                 colour = fold_change)) +
      ggplot2::geom_point(alpha = 0.9, na.rm = TRUE) +
      common_scales +
      ggplot2::labs(x = "Soil type × Treatment",
                    y = "LEfSe-enriched genus") +
      common_theme
  }
  
  # Legend
  legend_plot <- make_bubble_base(bubble_data) +
    ggplot2::theme(
      legend.position   = "right",
      legend.box        = "vertical",
      legend.title      = ggplot2::element_text(
        face = "bold", size = 22, colour = "black"),
      legend.text       = ggplot2::element_text(
        face = "bold", size = 18, colour = "black"),
      legend.key.height = grid::unit(0.95, "cm"),
      legend.key.width  = grid::unit(0.95, "cm"),
      legend.spacing.y  = grid::unit(0.5, "cm")) +
    ggplot2::guides(size = ggplot2::guide_legend(order = 1,
      override.aes = list(alpha = 1)),
      colour = ggplot2::guide_colourbar(order = 2,
        barheight = grid::unit(5.5, "cm"),
        barwidth  = grid::unit(1.1, "cm")))
  
  bubble_legend <- cowplot::get_legend(legend_plot)
  if (is.null(bubble_legend)) {
    stop("Failed to extract Figure 2b legends.")
  }
  
  legend_cell <- cowplot::ggdraw() +
    cowplot::draw_grob(bubble_legend,
                       x = 0.06, y = 0.04,
                       width = 0.88, height = 0.92)
  
  # Build group-specific panels
  bubble_panels <- lapply(plot_groups, function(g) {
    panel_df <- bubble_data %>%
      dplyr::filter(as.character(RefGroup) == g) %>%
      dplyr::mutate(GenusLabel = droplevels(GenusLabel))
    
    make_bubble_base(panel_df) +
      ggplot2::ggtitle(g) +
      ggplot2::theme(legend.position = "none")
  })
  
  # Align actual plotting regions
  aligned_panels <- cowplot::align_plots(plotlist = bubble_panels,
                                         align    = "hv",
                                         axis     = "lr")
  
  names(aligned_panels) <- plot_groups
  
  # Arrange 3 x 3 grid with legend in C_J position
  p_bubble <- cowplot::plot_grid(legend_cell,
                                 aligned_panels[["C_R"]],
                                 aligned_panels[["C_V"]],
                                 aligned_panels[["N_J"]],
                                 aligned_panels[["N_R"]],
                                 aligned_panels[["N_V"]],
                                 aligned_panels[["O_J"]],
                                 aligned_panels[["O_R"]],
                                 aligned_panels[["O_V"]],
                                 ncol = 3,
                                 nrow = 3,
                                 rel_widths  = c(1, 1, 1),
                                 rel_heights = c(1, 1, 1),
                                 align = "none")
  
  print(p_bubble)
  
  # ========================================================
  # 25. Save Figure 2b
  # ========================================================
  
  ggplot2::ggsave("figures/S_lefse_foldchange_bubbleplot.png",
                  plot   = p_bubble,
                  width  = bubble_width,
                  height = bubble_height,
                  units  = "in",
                  dpi    = 600,
                  bg     = "white",
                  limitsize = FALSE)
  
}

# ==========================================================
# 26. Combine figures 2a and 2b
# ==========================================================

# Extract the original legend
legend_2a <- cowplot::get_legend(p_tree)

# Cladogram without legend
cladogram_only <- p_tree +
  theme(legend.position = "none",
        plot.margin = margin(0, 0, 0, 0))

# Enlarge the cladogram within its allocated space
# without scaling the legend
p_tree_larger <- cowplot::ggdraw() +
  cowplot::draw_plot(cladogram_only,
                     x = -0.055,
                     y = -0.07,
                     width = 1.12,
                     height = 1.14) +
  cowplot::draw_grob(legend_2a,
                     x = 0.77,
                     y = 0.05,
                     width = 0.23,
                     height = 0.90)

p_tree_larger_solo <- cowplot::ggdraw() +
  cowplot::draw_plot(cladogram_only,
                     x = -0.07,
                     y = -0.04,
                     width = 1.06,
                     height = 1.08) +
  cowplot::draw_grob(legend_2a,
                     x = 0.77,
                     y = 0.05,
                     width = 0.23,
                     height = 0.90)

print(p_tree_larger)

# Save PNG
ggsave("figures/Figure_2.png",
       plot = p_tree_larger_solo,
       width = 18,
       height = 14,
       units = "in",
       dpi = 600,
       bg = "white",
       limitsize = FALSE)

# Combine with Figure 2b
fig3_combined <- cowplot::plot_grid(p_tree_larger,
                                    p_bubble,
                                    ncol = 1,
                                    rel_heights = c(1, 1.2),
                                    labels = c("A", "B"),
                                    label_size = 30,
                                    label_fontface = "bold",
                                    align = "v",
                                    axis = "l")

print(fig3_combined)

# ggsave("figures/Figure_3_combined.png",
#        plot   = fig3_combined,
#        width  = 18,
#        height = 26,
#        units  = "in",
#        dpi    = 600,
#        bg     = "white",
#        limitsize = FALSE)
