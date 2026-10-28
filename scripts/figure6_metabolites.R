# ============================================================================
# Figure 6 Metabolomics analysis
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(emmeans)
  library(pheatmap)
  library(gtable)
  library(cowplot)
})
set.seed(123)

# ---- 1. Configuration -------------------------------------------------------
infile   <- 'data/metabolomics.csv'
metafile <- 'data/meta.csv'
annfile  <- 'data/metabolite_annotation.csv'
for (f in c(infile, metafile, annfile)) if (!file.exists(f)) stop('Missing input: ', f)
dir.create('tables',  showWarnings = FALSE, recursive = TRUE)
dir.create('figures', showWarnings = FALSE, recursive = TRUE)

soil_levels  <- c('C', 'N', 'O')
amend_levels <- c('R', 'J', 'V')
group_levels <- c('C_R', 'C_J', 'C_V', 'N_R', 'N_J', 'N_V', 'O_R', 'O_J', 'O_V')
soil_names   <- c(C = 'Conventional', N = 'Natural', O = 'Organic')
amend_names  <- c(R = '100% RDF', J = 'Jeevamrit', V = 'Vermicompost')
soil_colours <- c(C = '#F8766D', N = '#00BA38', O = '#619CFF')
amend_shapes <- c(R = 17, J = 16, V = 15)

# Screening thresholds.
blank_multiplier  <- 5           # >= five times one exported solvent blank
min_detected_pots <- 2           # feature detected in at least two pot samples
# Detection means area > 0; blanks are not used for sample-wise subtraction.
n_heatmap         <- 30          # top-ranked features, not necessarily significant
pseudocount       <- 1           # log10(peak area + 1), same for all features


# ---- Figure styling: match final Figure 1 physical font/line sizes ----------
# Figure 1 is exported at 26 inches wide. Keeping 26 pt axis titles, 18 pt
# tick labels, 27/23 pt legend title/text and 30 pt panel tags preserves the
# same physical typography in this combined figure.
font_axis_title   <- 28
font_axis_text    <- 23
font_legend       <- 23
font_legend_title <- 27
font_panel        <- 30
standalone_border <- 0.9
combined_border_A <- 0.4   # visually matched to Figure 1A at combined size

heat_font_row          <- font_axis_text
heat_font_col          <- font_axis_text
heat_font_legend       <- font_legend
heat_axis_title_size   <- font_axis_title
class_label_width      <- 2.5
class_label_size       <- font_axis_text
heatmap_width          <- 26
heatmap_height         <- 14

# ---- Combined Figure 6 canvas -----------------------------------------------
combined_width         <- 18
combined_height        <- 19
combined_dpi           <- 600
upper_height           <- 0.35
top_pca_fraction       <- 0.80
top_pca_legend_frac    <- 0.20
bottom_heat_fraction   <- 0.80
bottom_legend_fraction <- 0.20

class_levels <- c('Glycosides', 'Terpenoids', 'Polyketides',
                  'Polyphenols', 'Alkaloids', 'Lipids and lipid-like molecules',
                  'Heterocyclic Compounds', 'Others', 'Carbohydrates',
                  'Peptides / Amino Acids', 'Nucleoside Analogues',
                  'Unresolved', 'Unannotated')

class_colours <- c('Glycosides'                      = '#C51B7D',
                   'Terpenoids'                      = '#4D9221',
                   'Polyketides'                     = '#762A83',
                   'Polyphenols'                     = '#B35806',
                   'Alkaloids'                       = '#1B7837',
                   'Lipids and lipid-like molecules' = '#2166AC',
                   'Heterocyclic Compounds'          = '#D6604D',
                   'Others'                          = '#666666',
                   'Carbohydrates'                   = '#E6AB02',
                   'Peptides / Amino Acids'          = '#5AB4AC',
                   'Nucleoside Analogues'            = '#AF8DC3',
                   'Unresolved'                      = '#969696',
                   'Unannotated'                     = '#D9D9D9')

# Consistent theme across this analysis and Figure 1.
plot_theme <- ggplot2::theme_classic(base_size = 18) +
  ggplot2::theme(
    text              = ggplot2::element_text(family = 'sans', colour = 'black'),
    axis.title        = ggplot2::element_text(size = font_axis_title, colour = 'black'),
    axis.text         = ggplot2::element_text(size = font_axis_text,  colour = 'black'),
    legend.title      = ggplot2::element_text(size = font_legend_title,
                                              colour = 'black'),
    legend.text       = ggplot2::element_text(size = font_legend, colour = 'black'),
    panel.border      = ggplot2::element_rect(colour = 'black', fill = NA,
                                              linewidth = standalone_border),
    panel.grid        = ggplot2::element_blank(),
    axis.line         = ggplot2::element_blank(),
    axis.ticks        = ggplot2::element_blank(),
    plot.background   = ggplot2::element_rect(fill = 'white', colour = NA),
    legend.background = ggplot2::element_rect(fill = 'white', colour = NA)
  )

# ---- 2. Import LC-MS data ------------------------------------------
# Compound Discoverer exports contain special characters in compound
# names, so use Windows-1252 encoding rather than UTF-8.

read_export <- function(path) {
  read.csv(path,
           check.names      = FALSE,
           stringsAsFactors = FALSE,
           fileEncoding     = "CP1252")
}

raw  <- read_export(infile)
meta <- read_export(metafile)
ann  <- read_export(annfile)

# Sample identifiers are captured ONLY from 'Area:' fields (not Group Area,
# Peak Rating or summary fields). The raw suffix and F-number are ignored.
area_cols <- grep('^Area: .*\\.raw \\(F[0-9]+\\)$', names(raw), value=TRUE)
if (!length(area_cols)) stop('No Compound Discoverer Area: *.raw (F#) columns found.')
sample_ids <- sub('^Area: (.*)\\.raw \\(F[0-9]+\\)$', '\\1', area_cols)
if (anyDuplicated(sample_ids)) stop('Duplicate sample codes in LC-MS area columns.')

pot_cols <- grepl('^T[1-9]R[12]$', sample_ids)
if (sum(pot_cols) != 18) {
  stop('Expected 18 pot columns (T1R1 ... T9R2); found ',sum(pot_cols),
       '. Inspect LC-MS area column names.')
}
# data.frame(Column     = area_cols,
#            SampleID   = sample_ids,
#            Pot_sample = pot_cols)

blank_idx <- which(toupper(sample_ids) %in% c('BLANK','W'))
if (length(blank_idx) != 1L) {
  stop('Expected exactly one exported BLANK area column; found ', length(blank_idx))
}

# Uniquely identify measured features by row, rather than removing rows with
# a repeated database-derived Name. Different adducts/isomers may share names.
raw$FeatureID <- sprintf('LCMS_%04d', seq_len(nrow(raw)))
feature_info  <- data.frame(
  FeatureID = raw$FeatureID,
  Compound  = trimws(as.character(raw[['Name']])),
  mz        = suppressWarnings(as.numeric(raw[['m/z']])),
  RT_min    = suppressWarnings(as.numeric(raw[['RT [min]']])),
  stringsAsFactors = FALSE)

ann_clean <- ann %>%
  dplyr::transmute(Compound   = trimws(as.character(`Compound Name`)),
                   Class      = trimws(as.character(Class)),
                   ShortLabel = trimws(as.character(ShortLabel))) %>%
  dplyr::filter(!is.na(Compound), Compound != "") %>%
  dplyr::mutate(Class = dplyr::if_else(
      is.na(Class) | Class == "", "Unannotated", Class),
    ShortLabel = dplyr::if_else(is.na(ShortLabel) | ShortLabel == "",
      Compound,
      ShortLabel)) %>%
  dplyr::distinct()

# Ensure each compound maps to only one annotation row.
conflicts <- ann_clean %>%
  dplyr::count(Compound) %>%
  dplyr::filter(n > 1)

if (nrow(conflicts) > 0) {
  stop("Conflicting annotations for: ", paste(conflicts$Compound, collapse = "; "))
}

feature_info <- feature_info %>%
  dplyr::left_join(ann_clean, by = "Compound") %>%
  dplyr::mutate(
    Class = dplyr::coalesce(Class, "Unannotated"),
    ShortLabel = dplyr::coalesce(ShortLabel, Compound, FeatureID)
  )

stopifnot(nrow(feature_info) == nrow(raw))

area_matrix <- sapply(area_cols, function(col) {
  x <- trimws(as.character(raw[[col]]))
  x[x %in% c('', 'NA', 'NaN', 'N/A')] <- NA_character_
  suppressWarnings(as.numeric(gsub(',', '', x, fixed=TRUE)))
})
if (!is.matrix(area_matrix)) area_matrix <- matrix(area_matrix,nrow=nrow(raw))
colnames(area_matrix) <- sample_ids
rownames(area_matrix) <- raw$FeatureID
if (any(!is.finite(area_matrix[!is.na(area_matrix)])) ||
    any(area_matrix < 0, na.rm=TRUE)) stop('Invalid negative or infinite peak area.')
# Missing exported area is treated as below detection (0), not imputed as a
# continuous concentration. Check this interpretation with the instrument lab.
n_missing <- sum(is.na(area_matrix))
if (n_missing) warning(n_missing,' missing area entries treated as non-detections (zero).')
area_matrix[is.na(area_matrix)] <- 0

# ---- 3. Map metadata and verify factorial design ----------------------------
meta <- meta %>%
  dplyr::mutate(Code      = trimws(as.character(Code)),
                Soiltype  = trimws(as.character(Soiltype)),
                Treatment = trimws(as.character(Treatment)),
                Replicate = as.integer(Replicate))
if (anyDuplicated(meta$Code)) stop('Duplicate Code entries in meta.csv')
pot_ids <- sample_ids[pot_cols]
if (!all(pot_ids %in% meta$Code)) {
  stop('LC-MS pot sample(s) absent from meta.csv: ',
       paste(setdiff(pot_ids,meta$Code), collapse=', '))
}

pot_meta <- meta[match(pot_ids, meta$Code), , drop = FALSE] %>%
  dplyr::mutate(Soiltype  = factor(Soiltype, levels = soil_levels),
                Treatment = factor(Treatment,levels=amend_levels),
                Group     = factor(paste(Soiltype, Treatment, sep='_'),
                                   levels = group_levels))
if (anyNA(pot_meta$Group)) stop('Unexpected soil history / amendment in metadata.')
rep_from_id <- as.integer(sub('^T[1-9]R([12])$', '\\1', pot_meta$Code))
if (!identical(rep_from_id, pot_meta$Replicate)) 
  stop('Replicate mismatch between code and metadata')
cell_n <- table(pot_meta$Group)
if (!all(cell_n == 2L)) stop('Expected exactly 2 LC-MS biological replicates per cell.')

# ---- 4. Feature QC: blank + detection screening -----------------------------
pot_raw    <- area_matrix[,pot_ids, drop = FALSE] # rows=features, cols=samples
blank_area <- area_matrix[,blank_idx]
n_detected <- rowSums(pot_raw > 0)
# For blank=0, any positive pot peak satisfies ratio; negative areas prohibited.
passes_blank     <- rowSums(pot_raw > pmax(blank_multiplier * blank_area, 0)) >= min_detected_pots
passes_detection <- n_detected >= min_detected_pots
passes_variance  <- apply(log10(pot_raw+pseudocount), 1, sd) > 0
keep <- passes_blank & passes_detection & passes_variance
if (sum(keep) < 2) stop('Too few features after screening. Review blank threshold and matrix.')
cat('Original features:', nrow(raw), '\nRetained after QC:',sum(keep),'\n')

# Save a single complete feature table, including screening outcomes (kept AND
# removed), annotation, QC diagnostics and inferential results below.
feature_qc <- feature_info %>%
  dplyr::mutate(Blank_area = blank_area,
                N_detected_pots = n_detected,
                Pass_blank = passes_blank,
                Pass_detection = passes_detection,
                Pass_variance = passes_variance,
                Retained = keep)
feature_mat <- t(pot_raw[keep,,drop = FALSE])   # samples x retained features
log_mat     <- log10(feature_mat + pseudocount)

# Sample QC: distributions & total areas before PCA. Total area must not be
# interpreted as calibrated metabolite abundance. No sample-wide scaling used.
sample_qc <- pot_meta %>%
  dplyr::mutate(Total_raw_area = rowSums(feature_mat),
                Median_log_area = apply(log_mat, 1, median),
                N_detected_features = rowSums(feature_mat > 0))
write.csv(sample_qc, 'tables/Metabolomics_sample_QC.csv', row.names = FALSE)

qc_long <- data.frame(Code = rownames(log_mat), 
                      log_mat, 
                      check.names = FALSE) %>%
  tidyr::pivot_longer(cols = -Code, 
                      names_to = 'FeatureID', 
                      values_to = 'Log10_area') %>%
  dplyr::left_join(pot_meta %>% 
                     dplyr::select(Code, 
                                   Soiltype, 
                                   Treatment, 
                                   Group), 
                   by = 'Code')

p_qc <- ggplot(qc_long, aes(x = Group, y = Log10_area, fill = Soiltype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.65, linewidth = 0.4) +
  scale_fill_manual(values = soil_colours, labels = soil_names, name = 'Soil history') +
  labs(x = 'Soil history × Amendment',
       y = 'log10(peak area + 1)',
       title = 'Signal distributions (no sample-wise normalisation)') +
  plot_theme + 
  theme(axis.text.x = element_text(angle = 45,hjust = 1))
print(p_qc)

# ggsave('figures/Metabolomics_signal_QC.png',
#        p_qc, width = 12, height = 7, dpi = 400, bg = 'white')

# ---- 5. PCA: log-transformed and feature-autoscaled --------------------------
# PCA scaling operates across FEATURES; it does NOT normalise sample totals.
pca    <- prcomp(log_mat,center = TRUE, scale. = TRUE)
var_pc <- 100 * pca$sdev ^ 2 / sum(pca$sdev ^ 2)
pca_scores <- as.data.frame(pca$x[, 1:2, drop = FALSE]) %>%
  dplyr::mutate(Code = rownames(pca$x)) %>%
  dplyr::left_join(pot_meta %>% 
                     dplyr::select(Code, Soiltype, Treatment), by = 'Code')

p_pca <- ggplot(pca_scores, 
                aes(PC1, PC2, colour = Soiltype, shape = Treatment)) +
  geom_hline(yintercept = 0, linetype = 'dashed', colour = 'grey75') +
  geom_vline(xintercept = 0, linetype = 'dashed', colour = 'grey75') +
  geom_point(size = 6, alpha = .9) +
  scale_colour_manual(values = soil_colours, labels = soil_names, name = 'Soil history') +
  scale_shape_manual(values  = amend_shapes, labels = amend_names, name = 'Amendment') +
  labs(x = sprintf('PC1 (%.1f%%)', var_pc[1]), 
       y = sprintf('PC2 (%.1f%%)', var_pc[2])) +
  coord_equal() + plot_theme
print(p_pca)

ggsave('figures/6a_Metabolomics_PCA.png', 
       p_pca, width = 10, height = 8, dpi = 600, bg = 'white')

# ---- 6. Per-feature two-way ANOVA -------------------------------------------
# Complete balanced factorial model: Soiltype + Treatment + interaction.
# With n=2/cell: 18 samples, 9 cell means, 9 residual degrees of freedom.
# In a balanced design, sequential ANOVA terms are orthogonal; use main-effect
# tests cautiously when interaction effects are large.
# ANOVA assumes independent observations and approximately comparable residual
# variances; n=2/cell limits power to diagnose these assumptions.
fit_one <- function(feature_id) {
  dd <- pot_meta %>%
    dplyr::mutate(y = as.numeric(log_mat[Code, feature_id]))
  model <- lm(y ~ Soiltype * Treatment, data = dd)
  a     <- anova(model)
  data.frame(FeatureID     = feature_id, 
             p_soil        = a['Soiltype', 'Pr(>F)'], 
             p_amendment   = a['Treatment', 'Pr(>F)'], 
             p_interaction = a['Soiltype:Treatment', 'Pr(>F)'], 
             residual_SD   = sqrt(deviance(model)/df.residual(model)), 
             stringsAsFactors = FALSE)
}

anova_res <- dplyr::bind_rows(lapply(colnames(log_mat), fit_one)) %>%
  dplyr::mutate(q_soil        = p.adjust(p_soil, method = 'BH'), 
                q_amendment   = p.adjust(p_amendment, method = 'BH'), 
                q_interaction = p.adjust(p_interaction, method = 'BH'), 
                min_q         = pmin(q_soil, q_amendment, q_interaction))

# ---- 7. Model-based comparisons with C_R -----------------------------------
# Estimate differences between mean LOG10 intensities. These correspond to
# log10 ratios of geometric mean (area+1), not ratios of arithmetic mean areas.
# emmeans CI and p values use the pooled residual variance from the factorial
# model; contrasts adjusted BH across ALL retained features and 8 comparisons.
contrasts_one <- function(feature_id) {
  dd <- pot_meta %>%
    dplyr::mutate(y = as.numeric(log_mat[Code, feature_id]), 
                  Group = factor(Group, levels = group_levels))
  mod <- lm(y ~ Group, data = dd)
  emm <- emmeans::emmeans(mod, ~Group)
  ct <- as.data.frame(summary(emmeans::contrast(emm, method = 'trt.vs.ctrl', ref = 1), 
                              infer = c(TRUE, TRUE), adjust = 'none'))
  data.frame(FeatureID = feature_id, 
             Group = sub(' - C_R$',  '',  as.character(ct$contrast)), 
             Log10_FC = ct$estimate, 
             CI_lower = ct$lower.CL, 
             CI_upper = ct$upper.CL, 
             p_value  = ct$p.value, 
             stringsAsFactors = FALSE)
}
contrast_res <- dplyr::bind_rows(lapply(colnames(log_mat), contrasts_one)) %>%
  dplyr::mutate(q_global = p.adjust(p_value, method = 'BH')) %>%
  dplyr::left_join(feature_info, by = 'FeatureID') %>%
  dplyr::mutate(Group = factor(Group, levels = group_levels[-1]))

# Add raw and log means for direct interpretation; C_R included.
group_means <- as.data.frame(feature_mat, check.names = FALSE) %>%
  dplyr::mutate(Code = rownames(feature_mat)) %>%
  tidyr::pivot_longer(cols = -Code, 
                      names_to = 'FeatureID', 
                      values_to = 'Peak_area') %>%
  dplyr::left_join(pot_meta %>% dplyr::select(Code, Group), 
                   by = 'Code') %>%
  dplyr::group_by(FeatureID, Group) %>%
  dplyr::summarise(Mean_raw_area   = mean(Peak_area), 
                   Mean_log10_area = mean(log10(Peak_area+pseudocount)), 
                   .groups         = 'drop')
contrast_res <- contrast_res %>%
  dplyr::left_join(group_means, by = c('FeatureID', 'Group'))

# Save only TWO feature-level result tables: full ANOVA and C_R contrasts.
all_stats <- feature_qc %>% dplyr::left_join(anova_res, 
                                             by = 'FeatureID')
write.csv(all_stats,    'tables/Metabolomics_feature_ANOVA.csv', row.names = FALSE)
write.csv(contrast_res, 'tables/Metabolomics_CR_contrasts.csv',  row.names = FALSE)

# ---- 8. Figure 5A-style heatmap: C_R-relative feature signals ---------------
# Rank by minimum BH-adjusted factorial q-value. Rankings are descriptive:
# the top n_heatmap features are drawn even if no features meet q < 0.05.
# Reorder these SELECTED features by chemical Class so contiguous class blocks
# can be labelled in a dedicated column, as in Figure 5A.
ranked <- anova_res %>%
  dplyr::arrange(min_q, FeatureID) %>%
  dplyr::slice_head(n = min(n_heatmap, nrow(anova_res)))

heat_meta <- ranked %>%
  dplyr::left_join(feature_info, by = 'FeatureID') %>%
  dplyr::mutate(
    Class = dplyr::if_else(is.na(Class) | Class == '', 'Unannotated', Class),
    # Preserve unrecognised class names as Unresolved instead of silently
    # assigning them to Unannotated or inventing an ontology category.
    Class = dplyr::if_else(Class %in% class_levels, Class, 'Unresolved'),
    Class = factor(Class, levels = class_levels),
    # Keep the feature identifier to distinguish repeated tentative names.
    FeatureLabel = ShortLabel) %>%
  dplyr::arrange(Class, min_q, FeatureID)

heat_ids <- heat_meta$FeatureID

missing_class <- heat_meta %>%
  dplyr::filter(as.character(Class) %in% c('Unannotated', 'Unresolved')) %>%
  dplyr::select(FeatureID, Compound, Class, mz, RT_min)
if (nrow(missing_class)) {
  message('Top ', n_heatmap, ' features with missing/unresolved classes (', nrow(missing_class), '):')
  print(missing_class, row.names = FALSE)
}
# Missing annotations are visible as grey strips; no extra CSV is created.

# Combine the eight model-based C_R contrasts with the zero-valued reference.
# Contrast estimates are differences in mean log10(area+1): they correspond to
# ratios of geometric means of (area+1), not calibrated concentrations.
heat_long <- contrast_res %>%
  dplyr::filter(FeatureID %in% heat_ids) %>%
  dplyr::transmute(FeatureID, Group = as.character(Group), Log10_FC)
heat_ref <- heat_meta %>%
  dplyr::transmute(FeatureID, Group = 'C_R', Log10_FC = 0)
heat_long <- dplyr::bind_rows(heat_long, heat_ref)
stopifnot(nrow(heat_long) == length(heat_ids) * length(group_levels),
          !anyDuplicated(heat_long[c('FeatureID', 'Group')]))

heat_wide <- heat_long %>%
  tidyr::pivot_wider(names_from = Group, values_from = Log10_FC) %>%
  dplyr::arrange(match(FeatureID, heat_ids))
heat_matrix <- as.matrix(heat_wide[, group_levels, drop = FALSE])
storage.mode(heat_matrix) <- 'double'
rownames(heat_matrix) <- heat_meta$FeatureID
if (anyNA(heat_matrix) || any(!is.finite(heat_matrix))) {
  stop('Non-finite/missing C_R heatmap values. Inspect contrast table.')
}

# pheatmap row annotation creates the narrow class-colour strip.
annotation_row <- data.frame(Class = factor(as.character(heat_meta$Class),
                                            levels = class_levels),
                             row.names = heat_meta$FeatureID)

# All treatment groups, including C_R, use the same continuous fold-change
# scale. C_R is exactly zero and therefore receives the midpoint colour.
heat_lim <- max(abs(heat_matrix), na.rm = TRUE)
if (!is.finite(heat_lim) || heat_lim <= 0) heat_lim <- 1
heat_colours <- grDevices::colorRampPalette(
  c('#2166AC', 'white', '#B2182B'))(100)
heat_breaks <- seq(-heat_lim, heat_lim, length.out = length(heat_colours) + 1L)

# pheatmap draws the class strip, matrix and right-hand feature names.
# Class labels remain to the LEFT of the strip; only the fold-change legend
# appears to the right (no separate reference or class legend).
p_heat <- pheatmap::pheatmap(
  heat_matrix,
  color                = heat_colours,
  breaks               = heat_breaks,
  legend               = FALSE,
  cluster_rows         = FALSE,
  cluster_cols         = FALSE,
  annotation_row       = annotation_row,
  annotation_colors    = list(Class = class_colours),
  annotation_names_row = FALSE,
  annotation_legend    = FALSE,
  labels_row           = heat_meta$FeatureLabel,
  border_color         = 'black',
  cellwidth            = 36,
  cellheight           = 23,
  fontsize_row         = heat_font_row,
  fontsize_col         = heat_font_col,
  fontsize             = heat_font_legend,
  angle_col            = 45,
  treeheight_row       = 0,
  treeheight_col       = 0,
  silent               = TRUE
)

# ---- Heatmap legend for the BOTTOM-RIGHT column --------------------------
# The reference C_R has a true log10 fold change of zero (white).
# Here and in the matrix: red = higher, white = unchanged, blue = lower.
# Legend is an independent grob, never squeezed into the heatmap's gtable.
# Use the SAME point sizes as the PCA legends, including the numeric ticks.
# Plotmath draws log[10] with a true subscript; this is LC-MS data,
# so the PICRUSt2-specific wording from Figure 5 is not applicable.
legend_title_size <- font_legend_title
legend_value_size <- font_legend
legend_parts <- list(
  grid::textGrob(
    label = expression(atop(log[10] * ' fold change',
                            'relative to C_R')),
    x = 0.04, y = 0.92, just = c('left', 'top'),
    gp = grid::gpar(fontsize = legend_title_size, col = 'black',
                    fontfamily = 'sans')
  )
)
legend_y_top <- 0.73
legend_y_bottom <- 0.15
nb <- length(heat_colours)

# Draw from negative (bottom) to positive (top).
for (i in seq_len(nb)) {
  yy <- legend_y_bottom + (i - 0.5) / nb * (legend_y_top - legend_y_bottom)
  legend_parts[[length(legend_parts) + 1L]] <- grid::rectGrob(
    x = 0.16, y = yy, width = 0.14,
    height = (legend_y_top - legend_y_bottom) / nb + 0.0005,
    gp = grid::gpar(fill = heat_colours[i], col = NA)
  )
}
legend_vals <- c(-heat_lim, 0, heat_lim)
for (j in seq_along(legend_vals)) {
  yy <- legend_y_bottom + (j - 1) / 2 * (legend_y_top - legend_y_bottom)
  legend_parts[[length(legend_parts) + 1L]] <- grid::textGrob(
    formatC(legend_vals[j], digits = 2, format = 'f'),
    x = 0.29, y = yy, just = c('left', 'centre'),
    gp = grid::gpar(fontsize = legend_value_size, col = 'black')
  )
}
fold_legend_grob <- do.call(grid::grobTree, legend_parts)

heat_gtable <- p_heat$gtable
matrix_layout <- heat_gtable$layout[
  heat_gtable$layout$name == 'matrix', , drop = FALSE
]
if (nrow(matrix_layout) != 1L) stop('Could not locate heatmap matrix.')

# ---- Grouped class labels to the LEFT, as in Figure 5A ---------------------
# The rows have already been sorted by Class. Label each contiguous class block
# once, centred vertically, immediately left of the narrow annotation strip.
# These labels replace the removed categorical legend.
row_classes  <- as.character(annotation_row[rownames(heat_matrix), 'Class'])
class_blocks <- rle(row_classes)
block_ends   <- cumsum(class_blocks$lengths)
block_starts <- c(1L, head(block_ends, -1L) + 1L)
n_heat_rows  <- nrow(heat_matrix)

class_display <- c(
  'Glycosides / Aminoglycosides'    = 'Glycosides /\nAminoglycosides',
  'Lipids and lipid-like molecules' = 'Lipids and lipid-like\nmolecules',
  'Heterocyclic Compounds'          = 'Heterocyclic\nCompounds',
  'Peptides / Amino Acids'          = 'Peptides /\nAmino Acids',
  'Nucleoside Analogues'            = 'Nucleoside Analogues')

# Matrix row indices do not change when a column is inserted.
matrix_layout <- heat_gtable$layout[heat_gtable$layout$name == 'matrix', 
                                    , drop = FALSE]
heat_gtable <- gtable::gtable_add_cols(heat_gtable, 
                                       grid::unit(class_label_width, 'in'), 
                                       pos = 0)

for (i in seq_along(class_blocks$values)) {
  cl    <- class_blocks$values[i]
  label <- if (cl %in% names(class_display)) unname(class_display[cl]) else cl
  centre_from_top <- (block_starts[i] + block_ends[i] - 1) /
    (2 * n_heat_rows)

  heat_gtable <- gtable::gtable_add_grob(heat_gtable,
    grid::textGrob(
      label,
      x = grid::unit(0.96, 'npc'),
      y = grid::unit(1 - centre_from_top, 'npc'),
      just = c('right', 'centre'),
      gp = grid::gpar(fontsize = class_label_size, col = 'black')),
    t = matrix_layout$t, b = matrix_layout$b,
    l = 1, r = 1,
    name = paste0('class_label_', i), clip = 'off')
}

# Add the x-axis title below the matrix (matching Figure 5A typography).
heat_gtable <- gtable::gtable_add_rows(heat_gtable, 
                                       grid::unit(0.70, 'in'), 
                                       pos = nrow(heat_gtable))
matrix_layout <- heat_gtable$layout[ heat_gtable$layout$name == 'matrix', 
                                     , drop = FALSE]
heat_gtable <- gtable::gtable_add_grob(heat_gtable,
  grid::textGrob('Soil history × Amendment',
                 gp = grid::gpar(fontsize = heat_axis_title_size, col = 'black')),
  t = nrow(heat_gtable), l = matrix_layout$l, r = matrix_layout$r,
  name = 'heatmap_x_axis_title')

# ---- 9. Export the standalone heatmap and the combined Figure 6 -------------
# Draw the heatmap without a fold-change legend as an optional standalone.
# The combined figure carries the fold-change legend to the right of Panel B.
grDevices::png('figures/6b_Metabolomics_CR_heatmap.png',
               width = heatmap_width, height = heatmap_height,
               units = 'in', res = 400, bg = 'white')
grid::grid.newpage()
grid::grid.draw(heat_gtable)
grDevices::dev.off()

# ---- Build combined Figure 6 ----------------------------------------------
# Extract only the PCA's soil-history and amendment legends. The colour-scale
# fold-change legend is placed beside the heatmap in the bottom row.
pca_for_legend <- p_pca +
  ggplot2::theme(
    legend.position = 'right',
    legend.direction = 'vertical',
    legend.box = 'vertical',
    legend.justification = 'left',
    legend.title = ggplot2::element_text(size = font_legend_title),
    legend.text = ggplot2::element_text(size = font_legend),
    legend.key.size = grid::unit(0.45, 'in')
  ) +
  ggplot2::guides(
    colour = ggplot2::guide_legend(title.position = 'top', order = 1),
    shape = ggplot2::guide_legend(title.position = 'top', order = 2)
  )

pca_legend <- cowplot::get_legend(pca_for_legend)
if (is.null(pca_legend)) stop('Could not extract PCA legends.')

# Panel A is scaled on the final canvas, so use the empirically tuned
# 0.4-mm border from Figure 1A rather than its 0.9-mm standalone border.
pca_no_legend <- p_pca +
  ggplot2::theme(
    legend.position = 'none',
    panel.border = ggplot2::element_rect(colour = 'black', fill = NA,
                                         linewidth = combined_border_A),
    axis.line = ggplot2::element_blank()
  )

# ---- Build combined Figure 6 ----------------------------------------------

# All coordinates are fractions of the complete figure canvas.

top_y <- 1 - upper_height

figure_6 <- cowplot::ggdraw() +
  cowplot::draw_plot(pca_no_legend,
                     x = 0.0,
                     y = top_y + 0.025,
                     width = top_pca_fraction - 0.04,
                     height = upper_height - 0.04) +
  cowplot::draw_grob(pca_legend,
                     x = top_pca_fraction + 0.002,
                     y = top_y + 0.05,
                     width = top_pca_legend_frac - 0.025,
                     height = upper_height - 0.08) +
  cowplot::draw_grob(heat_gtable,
                     x = 0,
                     y = 0,
                     width = bottom_heat_fraction - 0.015,
                     height = top_y - 0.01) +
  cowplot::draw_grob(fold_legend_grob,
                     x = bottom_heat_fraction + 0.005,
                     y = 0.2,
                     width = bottom_legend_fraction - 0.015,
                     height = top_y - 0.3) +
  cowplot::draw_plot_label('A',
                           x = 0.007,
                           y = 0.993,
                           size = font_panel,
                           fontface = 'bold') +
  cowplot::draw_plot_label('B',
                           x = 0.007,
                           y = top_y - 0.002,
                           size = font_panel,
                           fontface = 'bold')

# Export before printing: small RStudio plotting devices may not allocate
# enough room for the 35-feature heatmap and long compound names.
ggplot2::ggsave('figures/Figure_6.png',
                plot = figure_6,
                width = combined_width, height = combined_height,
                dpi = combined_dpi, bg = 'white', limitsize = FALSE)

# Optional display on a sufficiently large graphics device:
# print(figure_6)

# ---- 10. Concise console summary --------------------------------------------
cat('\nFeature count:', nrow(raw), 'original,', sum(keep), 'retained\n')
cat('Class annotations for retained features:',
    sum(feature_qc$Retained & feature_qc$Class != 'Unannotated'), '\n')
cat('BH q<0.05 — soil:', sum(anova_res$q_soil     < .05, na.rm = TRUE),
    '; amendment:',   sum(anova_res$q_amendment   < .05, na.rm = TRUE),
    '; interaction:', sum(anova_res$q_interaction < .05, na.rm = TRUE), '\n')
