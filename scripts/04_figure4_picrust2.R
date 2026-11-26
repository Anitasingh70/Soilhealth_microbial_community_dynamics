# -----------------------------------------------------------------------------
# FIGURE 4 | Predicted EC functions associated with C, P and N cycling
# -----------------------------------------------------------------------------

source("scripts/00_common.R")

# -----------------------------------------------------------------------------
# 1. Load data

m <- read_meta()
e <- read_ec(m)

ann <- read.csv("data/picrust2_cnp_annotation.csv",
                check.names = FALSE, stringsAsFactors = FALSE
)[, c("Function", "Description", "Pathway")]

ann$Function <- as.character(ann$Function)

# -----------------------------------------------------------------------------
# 2. Pathway order and colours

pathway_order <- c(
  "Cellulose",
  "Xylan",
  "Pectin",
  "Hemicellulose",
  "Chitin",
  "Starch",
  "Central carbon metabolism",
  "Organic phosphorus",
  "Organic nitrogen",
  "Inorganic nitrogen"
)

pathway_colours <- c(
  "Cellulose"                 = "#8c510a",
  "Xylan"                     = "#bf812d",
  "Pectin"                    = "#dfc27d",
  "Hemicellulose"             = "#f6e8c3",
  "Chitin"                    = "#80cdc1",
  "Starch"                    = "#35978f",
  "Central carbon metabolism" = "#01665e",
  "Organic phosphorus"        = "#66A61E",
  "Organic nitrogen"          = "#377eb8",
  "Inorganic nitrogen"        = "#984EA3"
)

pathway_domain <- c(
  "Cellulose"                 = "Carbon",
  "Xylan"                     = "Carbon",
  "Pectin"                    = "Carbon",
  "Hemicellulose"             = "Carbon",
  "Chitin"                    = "Carbon",
  "Starch"                    = "Carbon",
  "Central carbon metabolism" = "Carbon",
  "Organic phosphorus"        = "Phosphorus",
  "Organic nitrogen"          = "Nitrogen",
  "Inorganic nitrogen"        = "Nitrogen"
)

domain_order <- c(
  "Carbon",
  "Phosphorus",
  "Nitrogen"
)

domain_colours <- c(
  Carbon      = "#E6AB02",
  Phosphorus = "#66A61E",
  Nitrogen    = "#1F78B4"
)

# -----------------------------------------------------------------------------
# 3. Prepare annotation table

stopifnot(
  all(ann$Pathway %in% pathway_order),
  !anyDuplicated(ann$Function)
)

ann <- ann %>%
  mutate(
    Pathway = factor(Pathway, levels = pathway_order),
    Domain = factor(
      unname(pathway_domain[as.character(Pathway)]),
      levels = domain_order
    )
  ) %>%
  arrange(Pathway, Description)

stopifnot(!anyNA(ann$Domain))

row_ids <- ann$Function
row_labels <- make.unique(as.character(ann$Description))

# -----------------------------------------------------------------------------
# 4. Prepare complete EC abundance matrix

rel_mat <- as.matrix(e$relative)
storage.mode(rel_mat) <- "numeric"

stopifnot(
  !anyDuplicated(rownames(rel_mat)),
  !anyDuplicated(colnames(rel_mat)),
  all(is.finite(rel_mat)),
  all(rel_mat >= 0),
  all(row_ids %in% rownames(rel_mat)),
  all(colSums(rel_mat) > 0)
)

sample_totals <- colSums(rel_mat)
print(summary(sample_totals))

if (!all(abs(sample_totals - 1) < 1e-6)) {
  warning("EC sample totals differ from 1; check normalisation.")
}

ec_meta <- e$meta %>%
  dplyr::select(Code, Group, Soiltype, Treatment) %>%
  mutate(Code = as.character(Code),
         Group = factor(as.character(Group), levels = groups))

stopifnot(!anyDuplicated(ec_meta$Code),
          all(colnames(rel_mat) %in% ec_meta$Code))

ec_meta <- ec_meta[match(colnames(rel_mat), ec_meta$Code), , drop = FALSE]

stopifnot(identical(as.character(ec_meta$Code), colnames(rel_mat)),
          !anyNA(ec_meta$Group),
          !anyNA(ec_meta$Soiltype),
          !anyNA(ec_meta$Treatment),
          "C_R" %in% levels(ec_meta$Group))

cat("\nSamples per group:\n")
print(table(ec_meta$Group))

# -----------------------------------------------------------------------------
# 5. CLR transformation across ALL predicted EC functions

positive_values <- rel_mat[rel_mat > 0]
stopifnot(length(positive_values) > 0)

pseudocount <- min(positive_values) / 2

cat("\nCLR pseudocount:", pseudocount, "\n")

log_mat <- log(rel_mat + pseudocount)

clr_mat <- sweep(log_mat, 2, colMeans(log_mat), FUN = "-")

stopifnot(identical(dimnames(clr_mat), dimnames(rel_mat)),
          all(is.finite(clr_mat)))

# ---- Whole-profile EC PERMANOVA (used by Figure 2) ----------------------------

# Euclidean distance between samples on the complete CLR-transformed EC profile.
# This is an omnibus test, distinct from the selected-EC univariate analyses.
set.seed(123)
ec_permanova <- fit_permanova(
  dist(t(clr_mat)), ec_meta, 'Predicted EC profile', 9999)

write_tbl(
  as.data.frame(ec_permanova$raw) %>% tibble::rownames_to_column('Term'),
  'Figure_4_PERMANOVA.csv')

# -----------------------------------------------------------------------------
# 6. Prepare long-format tables

long_rel <- as.data.frame(rel_mat[row_ids, , drop = FALSE],
                          check.names = FALSE) %>%
  tibble::rownames_to_column("Function") %>%
  pivot_longer(-Function,
               names_to = "Code",
               values_to = "Relative") %>%
  left_join(ec_meta, by = "Code") %>%
  left_join(ann, by = "Function")

long_clr <- as.data.frame(clr_mat[row_ids, , drop = FALSE],
                          check.names = FALSE) %>%
  tibble::rownames_to_column("Function") %>%
  pivot_longer(-Function,
               names_to = "Code",
               values_to = "CLR") %>%
  left_join(ec_meta, by = "Code") %>%
  left_join(ann, by = "Function")

stopifnot(!anyNA(long_rel$Group),
          !anyNA(long_clr$Group),
          !anyNA(long_clr$CLR))

# -----------------------------------------------------------------------------
# 7. Factorial ANOVAs on CLR-transformed EC values

ec_tests <- long_clr %>%
  group_by(Function) %>%
  group_modify(~ {
    
    mod <- lm(CLR ~ Soiltype * Treatment,
              data = .x)
    
    z <- as.data.frame(anova(mod))
    
    tibble(p_history = z$`Pr(>F)`[1],
           p_amendment = z$`Pr(>F)`[2],
           p_interaction = z$`Pr(>F)`[3])
    
  }) %>%
  ungroup() %>%
  mutate(q_history = p.adjust(p_history, method = "BH"),
         q_amendment = p.adjust(p_amendment, method = "BH"),
         q_interaction = p.adjust(p_interaction, method = "BH")) %>%
  left_join(ann, by = "Function")

write_tbl(ec_tests, "Figure_4_EC_factorial_tests_CLR_FDR.csv")

# -----------------------------------------------------------------------------
# 8. Dunnett comparisons against C_R

dunnett_one <- function(fun) {
  
  dat <- long_clr %>%
    filter(Function == fun) %>%
    mutate(Group = factor(as.character(Group), levels = groups))
  
  mod <- lm(CLR ~ Group, data = dat)
  
  emm <- emmeans::emmeans(mod, ~ Group)
  
  ref_index <- match("C_R", levels(dat$Group))
  
  stopifnot(!is.na(ref_index))
  
  comparisons <- emmeans::contrast(emm,
                                   method = "trt.vs.ctrl",
                                   ref = ref_index,
                                   adjust = "dunnett")
  
  out <- as.data.frame(summary(comparisons, infer = c(TRUE, TRUE)))
  
  out %>%
    transmute(Function = fun,
              Group = sub(" - C_R$", "", contrast),
              estimate = estimate,
              lower = lower.CL,
              upper = upper.CL,
              p_dunnett = p.value)
}

dunnett_tbl <- bind_rows(lapply(row_ids, dunnett_one)) %>%
  mutate(q_FDR = p.adjust(p_dunnett, method = "BH"),
         stars = case_when(q_FDR < 0.001 ~ "***",
                           q_FDR < 0.01 ~ "**",
                           q_FDR < 0.05 ~ "*",
                           TRUE ~ "")) %>%
  left_join(ann, by = "Function")

cat("\nFDR-significant comparisons:",
    sum(dunnett_tbl$q_FDR < 0.05, na.rm = TRUE), "of",
    nrow(dunnett_tbl), "\n")

write_tbl(dunnett_tbl, "Figure_4_EC_Dunnett_vs_CR_CLR_FDR.csv")

# -----------------------------------------------------------------------------
# 9. Mean relative abundance and within-function Z-scores

plot_df <- long_rel %>%
  group_by(Function, Group) %>%
  summarise(MeanRelative = mean(Relative),
            .groups = "drop") %>%
  left_join(dunnett_tbl %>%
              dplyr::select(Function, Group, p_dunnett, q_FDR, stars),
            by = c("Function", "Group")) %>%
  left_join(ann %>%
              dplyr::select(Function, Description, Pathway, Domain),
            by = "Function") %>%
  mutate(stars = tidyr::replace_na(stars, ""),
         Group = factor(Group, levels = groups)) %>%
  group_by(Function) %>%
  mutate(
    Z = if (sd(MeanRelative, na.rm = TRUE) > 0) {
      (MeanRelative - mean(MeanRelative, na.rm = TRUE)) /
        sd(MeanRelative, na.rm = TRUE)
    } else {
      0
    }
  ) %>%
  ungroup()

# C_R is the reference
plot_df$stars[as.character(plot_df$Group) == "C_R"] <- ""

write_tbl(plot_df, "Figure_4_EC_heatmap_values.csv")

# -----------------------------------------------------------------------------
# 10. Create heatmap matrices

z_wide <- plot_df %>%
  dplyr::select(Function, Group, Z) %>%
  pivot_wider(names_from = Group, values_from = Z)

z_df <- as.data.frame(z_wide)
rownames(z_df) <- z_df$Function
z_df$Function <- NULL

heat_mat <- as.matrix(z_df)
storage.mode(heat_mat) <- "numeric"

star_wide <- plot_df %>%
  dplyr::select(Function, Group, stars) %>%
  pivot_wider(names_from = Group,
              values_from = stars,
              values_fill = "")

star_df <- as.data.frame(star_wide)
rownames(star_df) <- star_df$Function
star_df$Function <- NULL

star_mat <- as.matrix(star_df)

heat_mat <- heat_mat[row_ids, groups, drop = FALSE]
star_mat <- star_mat[row_ids, groups, drop = FALSE]

stopifnot(identical(dimnames(heat_mat), dimnames(star_mat)),
          all(is.finite(heat_mat)))

# -----------------------------------------------------------------------------
# 11. Domain and pathway annotation bars

domain_values <- factor(as.character(ann$Domain),
                        levels = domain_order)

pathway_values <- factor(as.character(ann$Pathway),
                         levels = pathway_order)

row_ha <- ComplexHeatmap::rowAnnotation(Domain = domain_values,
                                        Pathway = pathway_values,
                                        col = list(Domain = domain_colours,
                                                   Pathway = pathway_colours),
                                        simple_anno_size = grid::unit(5, "mm"),
                                        gap = grid::unit(1.5, "mm"),
                                        show_annotation_name = FALSE,
                                        show_legend = FALSE)

# -----------------------------------------------------------------------------
# 11a. Soil-history annotation above the nine heatmap columns
# Match Figure 1B: narrow borderless coloured strip with history names above.
# ComplexHeatmap requires an annotation object rather than ggplot tiles.

soil_by_group <- as.character(ec_meta$Soiltype[
  match(groups, as.character(ec_meta$Group))
])
stopifnot(
  length(soil_by_group) == ncol(heat_mat),
  !anyNA(soil_by_group),
  all(soil_by_group %in% soil_levels),
  all(soil_by_group %in% names(soil_colors)),
  identical(soil_by_group, rep(soil_levels, each = 3L))
)

history_labels <- c('Conventional', 'Natural', 'Organic')

# Empty row reserves space for three centred labels, drawn after the heatmap.
# The simple annotation below it creates the coloured strip itself.
soil_top_ha <- ComplexHeatmap::HeatmapAnnotation(
  History_labels = ComplexHeatmap::anno_empty(
    height = grid::unit(7, 'mm'), border = FALSE
  ),
  # Provide a plain atomic character vector and a named colour mapping.
  # This avoids the ComplexHeatmap rle() error from an annotation value.
  Soil_history = as.character(soil_by_group),
  col = list(Soil_history = soil_colors),
  simple_anno_size = grid::unit(1.8, 'mm'),
  border = FALSE,
  gap = grid::unit(0, 'mm'),
  show_annotation_name = FALSE,
  show_legend = FALSE
)

# -----------------------------------------------------------------------------
# 12. Heatmap colour scale

lim <- max(abs(heat_mat), na.rm = TRUE)

if (!is.finite(lim) || lim == 0) {
  lim <- 1
}

col_fun <- circlize::colorRamp2(c(-lim, 0, lim),
                                c("#2166AC", "#FFFFFF", "#B2182B"))

# -----------------------------------------------------------------------------
# 13. Text and cell dimensions

row_font_size     <- 14
column_font_size  <- 15
star_font_size    <- 13
axis_title_size   <- 20

legend_title_size <- 18
legend_text_size  <- 16

cell_height_mm    <- 7
cell_width_mm     <- 12

# -----------------------------------------------------------------------------
# 14. Construct heatmap

ht <- ComplexHeatmap::Heatmap(
  heat_mat,
  
  name = "Mean Z-score",
  col = col_fun,
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  left_annotation = row_ha,
  top_annotation = soil_top_ha,
  
  row_labels = row_labels,
  row_names_side = "right",
  row_names_gp = grid::gpar(fontsize = row_font_size, col = "black"),
  row_names_max_width = grid::unit(125, "mm"),
  
  # Treatment labels directly beneath heatmap
  column_names_side = "bottom",
  column_names_rot = 45,
  column_names_gp = grid::gpar(fontsize = column_font_size, col = "black"),
  
  # Reserve the standard bottom title region BELOW the column labels.
  # The text is drawn manually later to centre it on the heatmap matrix.
  column_title = " ",
  column_title_side = "bottom",
  column_title_gp = grid::gpar(fontsize = axis_title_size, col = "black"),
  
  # No bottom annotation: that was previously above the column labels.
  bottom_annotation = NULL,
  
  width  = grid::unit(ncol(heat_mat) * cell_width_mm, "mm"),
  height = grid::unit(nrow(heat_mat) * cell_height_mm, "mm"),
  
  rect_gp = grid::gpar(col = "grey80", lwd = 0.5),
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    
    lab <- star_mat[i, j]
    
    if (!is.na(lab) && nzchar(lab)) {
      grid::grid.text(lab,
                      x = x,
                      y = y,
                      gp = grid::gpar(fontsize = star_font_size,
                                      fontface = "bold",
                                      col = "black"))
    }
  },
  
  heatmap_legend_param = list(title = "Mean Z-score",
                              at = seq(-lim, lim, length.out = 5),
                              labels = sprintf("%.1f",
                                               seq(-lim, lim, length.out = 5)),
                              title_gp = grid::gpar(fontsize = legend_title_size,
                                                    fontface = "plain"),
                              labels_gp = grid::gpar(fontsize = legend_text_size),
                              legend_height = grid::unit(50, "mm")),
  show_heatmap_legend = TRUE,
  row_title = NULL)

# -----------------------------------------------------------------------------
# 15. Domain and pathway legends

lgd_domain <- ComplexHeatmap::Legend(
  title       = "Domain",
  at          = domain_order,
  legend_gp   = grid::gpar(fill = unname(domain_colours[domain_order])),
  title_gp    = grid::gpar(fontsize = legend_title_size, fontface = "plain"),
  labels_gp   = grid::gpar(fontsize = legend_text_size),
  grid_height = grid::unit(5, "mm"),
  grid_width  = grid::unit(5, "mm"))

lgd_pathway <- ComplexHeatmap::Legend(
  title       = "Pathway",
  at          = pathway_order,
  legend_gp   = grid::gpar(fill = unname(pathway_colours[pathway_order])),
  title_gp    = grid::gpar(fontsize = legend_title_size, fontface = "plain"),
  labels_gp   = grid::gpar(fontsize = legend_text_size),
  grid_height = grid::unit(5, "mm"),
  grid_width  = grid::unit(5, "mm"))

# -----------------------------------------------------------------------------
# 16. Draw heatmap and position x-axis title precisely

draw_figure4 <- function() {
  
  ht_drawn <- ComplexHeatmap::draw(
    ht,
    
    heatmap_legend_side = "right",
    align_heatmap_legend = "heatmap_top",
    merge_legends = TRUE,
    legend_grouping = "adjusted",
    
    heatmap_legend_list = list(lgd_domain, lgd_pathway),
    
    show_annotation_legend = FALSE,
    
    # Bottom, left, top, right
    padding = grid::unit(c(5, 5, 3, 3), "mm"))
  
  # History labels are centred over each block of three amendment columns.
  # Annotation names and tile borders are intentionally suppressed.
  ComplexHeatmap::decorate_annotation('History_labels', {
    grid::grid.text(
      label = history_labels,
      x = grid::unit(c(1.5, 4.5, 7.5) / 9, 'npc'),
      y = grid::unit(0.5, 'npc'),
      gp = grid::gpar(fontsize = 15, col = 'black')
    )
  })

  # Find the horizontal centre of the nine heatmap columns.
  # deviceLoc() returns coordinates in the graphics-device space.
  title_x <- NULL
  
  ComplexHeatmap::decorate_heatmap_body(
    "Mean Z-score", {
      
      title_x <<- grid::deviceLoc(
        x = grid::unit(0.5, "npc"),
        y = grid::unit(0.5, "npc")
      )$x
      
    }
  )
  
  # Find the vertical centre of the reserved bottom-title region.
  # This region is BELOW the rotated treatment labels.
  title_y <- NULL
  
  ComplexHeatmap::decorate_column_title(
    "Mean Z-score", {
      
      title_y <<- grid::deviceLoc(
        x = grid::unit(0.5, "npc"),
        y = grid::unit(0.5, "npc")
      )$y
      
    }
  )
  
  # Return to the root viewport and draw the title at:
  # x = centre of heatmap cells
  # y = centre of bottom-title region
  grid::upViewport(0)
  
  grid::grid.text("Soil history × Amendment",
                  x = title_x,
                  y = title_y,
                  gp = grid::gpar(fontsize = axis_title_size, col = "black"))
  
  invisible(ht_drawn)
}

# Display figure
draw_figure4()

# -----------------------------------------------------------------------------
# 17. Save publication-quality outputs

dir.create("figures", recursive = TRUE, showWarnings = FALSE)

# Allow sufficient space for the rows, column labels and legends,
# without adding excessive whitespace.

fig_height <- max(7,
                  nrow(heat_mat) * cell_height_mm / 25.4 + 1.8)

fig_width <- 12.8

# PNG at 300 dpi
grDevices::png(filename = "figures/Figure_4.png",
               width = fig_width,
               height = fig_height,
               units = "in",
               res = 300)

draw_figure4()
grDevices::dev.off()
