# ============================================================================
# FIGURE 3 | PICRUSt2-inferred carbon, nitrogen and phosphorus functions
# Heatmap: log10 fold change relative to conventional soil + RDF
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(pheatmap)
  library(gtable)
})

dir.create('Figures', recursive = TRUE, showWarnings = FALSE)
dir.create('Tables',  recursive = TRUE, showWarnings = FALSE)

# Source data, curated enzyme selection, and authoritative sample key.
ec_path   <- 'data/picrust2.csv'
cnp_path  <- 'data/picrust2_cnp_annotation.csv'
meta_path <- 'data/meta.csv'

for (f in c(ec_path, cnp_path, meta_path)) {
  if (!file.exists(f)) stop('Missing input: ', f)
}

control_group <- 'C_R'

group_order   <- c('C_R','C_J','C_V', 'N_R','N_J','N_V', 'O_R','O_J','O_V')

pathway_order <- c('Cellulose',
                   'Xylan',
                   'Pectin',
                   'Hemicellulose',
                   'Chitin',
                   'Starch',
                   'Central carbon metabolism',
                   'Organic phosphorous',
                   'Organic nitrogen')

pathway_colours <- c('Cellulose'                 = '#8c510a',
                     'Xylan'                     = '#bf812d',
                     'Pectin'                    = '#dfc27d',
                     'Hemicellulose'             = '#f6e8c3',
                     'Chitin'                    = '#80cdc1',
                     'Starch'                    = '#35978f',
                     'Central carbon metabolism' = '#01665e',
                     'Organic phosphorous'       = '#4daf4a',
                     'Organic nitrogen'          = '#377eb8')

heat_colours <- grDevices::colorRampPalette(c('navy', 'white', 'red'))(100)

# ---- Figure settings -------------------------------------------------------

font_axis_title        <- 26
font_axis_text         <- 19
font_legend            <- 19
pathway_label_size     <- 20
pathway_label_width    <- 2.35

heat_cell_width        <- 28
heat_cell_height       <- 19
row_label_gap_mm       <- 0

legend_left_shift_in   <- 0.45
legend_drop_in         <- 0.42

export_top_margin_in    <- 0.01
export_bottom_margin_in <- 0.18
export_left_margin_in   <- 0.18
export_right_margin_in  <- 0.95

# ---- Read and validate EC table, selection and sample metadata -------------

# EC table is the source of abundance values.
# The CNP table supplies the EC identifier, human-readable
# description, pathway and their row order.

ec <- utils::read.csv(ec_path,
                      check.names = FALSE,
                      stringsAsFactors = FALSE)

selection <- utils::read.csv(cnp_path,
                             check.names = FALSE,
                             stringsAsFactors = FALSE
)[, c("Function", "Description", "Pathway"), drop = FALSE]

meta <- utils::read.csv(meta_path,
                        check.names = FALSE,
                        stringsAsFactors = FALSE)

if (!all(c('function', 'description') %in% names(ec))) {
  stop('EC table must contain function and description columns.')
}

if (!all(c('Function', 'Description', 'Pathway') %in% names(selection))) {
  stop('CNP selection must contain Function, Description and Pathway.')
}

if (!all(c('Code', 'Soiltype', 'Treatment') %in% names(meta))) {
  stop('meta.csv must contain Code, Soiltype and Treatment columns.')
}

# "function" is a reserved keyword in R.
# Access this column using [[ ]] rather than $.
ec[["function"]] <- trimws(as.character(ec[["function"]]))

selection <- selection |>
  dplyr::transmute(Function    = trimws(as.character(Function)),
                   Description = trimws(as.character(Description)),
                   Pathway     = trimws(as.character(Pathway)))

# PICRUSt2 EC exports can include a trailing blank row.
# Remove only fully empty non-enzyme records, never records
# with an identifier.

ec <- ec[!is.na(ec[["function"]]) & nzchar(ec[["function"]]),
         ,
         drop = FALSE]

if (anyDuplicated(ec[["function"]])) {
  stop('Duplicate EC identifiers in EC table.')
}

if (
  anyNA(selection$Function) ||
  any(!nzchar(selection$Function)) ||
  anyDuplicated(selection$Function)
) {
  stop('Selection has missing or duplicate EC identifiers.')
}

if (
  anyNA(selection$Description) ||
  any(!nzchar(selection$Description)) ||
  anyDuplicated(selection$Description)
) {
  stop('Selection descriptions must be unique and non-empty for heatmap rows.')
}

if (any(!selection$Pathway %in% pathway_order)) {
  stop(
    'Unknown pathway(s): ',
    paste(setdiff(selection$Pathway, pathway_order), collapse = ', ')
  )
}

missing_ec <- setdiff(selection$Function, ec[["function"]])

if (length(missing_ec)) {
  stop('Curated EC(s) missing from PICRUSt2 output: ',
       paste(missing_ec, collapse = ', '))
}

# ---- Sample metadata -------------------------------------------------------

sample_cols <- grep('^T[1-9]R[1-4]$',
                    names(ec),
                    value = TRUE)

if (!length(sample_cols) || anyDuplicated(sample_cols)) {
  stop('Expected unique EC sample columns such as T1R1 ... T9R4.')
}

if (length(setdiff(
  names(ec),
  c('function', 'description', sample_cols)
))) {
  warning('Ignoring additional non-sample columns in EC table.')
}

# Extract sample metadata using an explicit ID join,
# not an assumed T1...T9 order.

meta <- meta |>
  dplyr::mutate(Code      = trimws(as.character(Code)),
                Soiltype  = trimws(as.character(Soiltype)),
                Treatment = trimws(as.character(Treatment)),
                Group     = paste(Soiltype, Treatment, sep = '_'))

if (anyDuplicated(meta$Code)) {
  stop('Duplicate Code identifiers in meta.csv.')
}

if (!all(sample_cols %in% meta$Code)) {
  stop(
    'Sample(s) absent from meta.csv: ',
    paste(setdiff(sample_cols, meta$Code), collapse = ', ')
  )
}

metadata <- meta[match(sample_cols, meta$Code), , drop = FALSE]

metadata$sample_id <- sample_cols

if (!setequal(metadata$Group, group_order)) {
  stop('PICRUSt2 samples do not cover all nine expected groups.')
}

if (
  anyNA(metadata$Group) ||
  any(!metadata$Group %in% group_order)
) {
  stop('Unexpected soil history/amendment combination in meta.csv.')
}

# Confirm unique replicates within group.
# The T#R# suffix is used as a sample key, but group identity
# comes exclusively from metadata.

if (anyDuplicated(metadata[c('Group', 'sample_id')])) {
  stop('Duplicated group/sample combination.')
}

# ---- Normalise EC abundances -----------------------------------------------

# Normalise each sample to the total predicted abundance of
# ALL ECs BEFORE selecting the curated enzymes.
#
# This avoids selection-dependent denominators.

ec_values <- as.matrix(ec[, sample_cols, drop = FALSE])

storage.mode(ec_values) <- 'double'

if (
  any(!is.finite(ec_values)) ||
  any(ec_values < 0)
) {
  stop('EC table contains non-finite or negative abundances.')
}

column_totals <- colSums(ec_values)

if (any(column_totals <= 0)) {
  stop('EC sample has zero total abundance.')
}

ec_relative <- sweep(ec_values, 2, column_totals, '/')

# ---- Select curated enzymes ------------------------------------------------

# Use curated order and annotations.
# No manual editing of abundance rows.

selected_idx <- match(selection$Function, ec[["function"]])

cnp <- selection |>
  dplyr::transmute(Pathway,
                   Description,
                   Function)

cnp[sample_cols] <- as.data.frame(ec_relative[selected_idx, , drop = FALSE])

# Metadata corresponds to EC column names.
# Preserve identical sample IDs for joining.

cnp_samples <- sample_cols

# ---- Export reproducibility tables ----------------------------------------

utils::write.csv(cnp[, c('Function', 'Description', 'Pathway'), drop = FALSE],
                 'Tables/Figure_3_selected_EC_lookup.csv', row.names = FALSE)

utils::write.csv(metadata[, c('sample_id', 'Soiltype', 'Treatment', 'Group'),
                          drop = FALSE],
                 'Tables/Figure_3_EC_sample_key.csv', row.names = FALSE)

utils::write.csv(data.frame(sample_id          = sample_cols,
                            total_EC_abundance = column_totals),
                 'Tables/Figure_3_EC_sample_totals.csv', row.names = FALSE)

# ---- Relative abundances and C_R fold changes -----------------------------

cnp_long <- cnp %>%
  tidyr::pivot_longer(cols = dplyr::all_of(cnp_samples),
                      names_to = 'sample_id',
                      values_to = 'abundance') %>%
  dplyr::left_join(metadata,
                   by = 'sample_id')

cnp_summary <- cnp_long %>%
  dplyr::group_by(Pathway, Description, Group) %>%
  dplyr::summarise(mean_abundance = mean(abundance),
                   .groups = 'drop') %>%
  dplyr::group_by(Pathway, Description) %>%
  dplyr::mutate(CR_mean     = mean_abundance[Group == control_group],
                fold_change = mean_abundance / CR_mean,
                log10_FC    = log10(fold_change)) %>%
  dplyr::ungroup()

if (any(!is.finite(cnp_summary$log10_FC))) {
  stop('Non-finite CNP log10 fold changes: ', 'inspect zero/missing group means.')
}

# ---- Heatmap matrix --------------------------------------------------------

heat_df <- cnp_summary %>%
  dplyr::select(Pathway,
                Description,
                Group,
                log10_FC) %>%
  tidyr::pivot_wider(names_from = Group,
                     values_from = log10_FC) %>%
  dplyr::mutate(Pathway = factor(Pathway, levels = pathway_order)) %>%
  dplyr::arrange(Pathway)

if (anyNA(heat_df$Pathway)) {
  stop('Unrecognised pathway in CNP input.')
}

heat_matrix           <- as.matrix(heat_df[, group_order, drop = FALSE])

rownames(heat_matrix) <- heat_df$Description

storage.mode(heat_matrix) <- 'double'

if (anyNA(heat_matrix)) {
  stop('Missing heatmap values. Check sample groups.')
}

annotation_row <- data.frame(Pathway   = heat_df$Pathway, 
                             row.names = heat_df$Description)

# ---- Heatmap colours -------------------------------------------------------

# Symmetric colour range centred on zero,
# with a single continuous legend.

heat_lim <- max(abs(heat_matrix))

if (!is.finite(heat_lim) || heat_lim <= 0) {
  heat_lim <- 1
}

heat_breaks <- seq(-heat_lim,
                   heat_lim,
                   length.out = length(heat_colours) + 1)

# ---- Build pheatmap --------------------------------------------------------

p_heat <- pheatmap::pheatmap(
  heat_matrix,
  color                = heat_colours,
  breaks               = heat_breaks,
  cluster_rows         = FALSE,
  cluster_cols         = FALSE,
  annotation_row       = annotation_row,
  annotation_colors    = list(Pathway = pathway_colours),
  annotation_legend    = FALSE,
  annotation_names_row = FALSE,
  legend               = TRUE,
  legend_breaks        = c(-heat_lim, 0, heat_lim),
  legend_labels        = formatC(c(-heat_lim, 0, heat_lim),
                                 format = 'f',
                                 digits = 2),
  border_color         = '#D9D9D9',
  cellwidth            = heat_cell_width,
  cellheight           = heat_cell_height,
  fontsize_row         = font_axis_text,
  fontsize_col         = font_axis_text,
  fontsize             = font_legend,
  angle_col            = 45,
  treeheight_row       = 0,
  treeheight_col       = 0,
  silent               = TRUE
)

# ---- Add pathway labels ----------------------------------------------------

heat_gtable <- p_heat$gtable

# Bring the continuous colour legend closer to
# the feature descriptions.

row_name_layout <- heat_gtable$layout[heat_gtable$layout$name == 'row_names',
                                      ,
                                      drop = FALSE]

if (nrow(row_name_layout) == 1L) {
  
  row_name_grob <- heat_gtable$grobs[[which(heat_gtable$layout$name == 'row_names')]]
  
  heat_gtable$widths[row_name_layout$l] <- grid::grobWidth(row_name_grob) +
    grid::unit(row_label_gap_mm, 'mm')
}

matrix_layout <- heat_gtable$layout[heat_gtable$layout$name == 'matrix',
                                    ,
                                    drop = FALSE]

if (nrow(matrix_layout) != 1L) {
  stop('Could not find heatmap matrix in gtable.')
}

row_pathways <- as.character(annotation_row[rownames(heat_matrix), 'Pathway'])

blocks <- rle(row_pathways)

ends <- cumsum(blocks$lengths)

starts <- c(1L,
            head(ends, -1L) + 1L)

pathway_display <- c('Central carbon metabolism' = 'Central carbon\nmetabolism',
                     'Organic phosphorous' = 'Organic\nphosphorous')

heat_gtable <- gtable::gtable_add_cols(heat_gtable,
                                       grid::unit(pathway_label_width, 'in'),
                                       pos = 0)

for (i in seq_along(blocks$values)) {
  
  name <- blocks$values[i]
  
  label <- if (name %in% names(pathway_display)) {
    pathway_display[[name]]
  } else {
    name
  }
  
  centre <- (starts[i] + ends[i] - 1) / (2 * nrow(heat_matrix))
  
  heat_gtable <- gtable::gtable_add_grob(
    heat_gtable,
    grid::textGrob(label,
                   x = grid::unit(0.96, 'npc'),
                   y = grid::unit(1 - centre, 'npc'),
                   just = c('right', 'centre'),
                   gp = grid::gpar(fontsize = pathway_label_size,
                                   col = 'black')),
    t = matrix_layout$t,
    b = matrix_layout$b,
    l = 1,
    r = 1,
    name = paste0('pathway_label_', i),
    clip = 'off')
}

# ---- Add x-axis title ------------------------------------------------------

matrix_layout <- heat_gtable$layout[heat_gtable$layout$name == 'matrix',
                                    ,
                                    drop = FALSE]

heat_gtable <- gtable::gtable_add_rows(heat_gtable,
                                       grid::unit(0.65, 'in'),
                                       pos = nrow(heat_gtable))

heat_gtable <- gtable::gtable_add_grob(
  heat_gtable,
  grid::textGrob('Soil type × Treatment',
                 gp = grid::gpar(fontsize = font_axis_title,
                                 col = 'black')),
  t = nrow(heat_gtable),
  l = matrix_layout$l,
  r = matrix_layout$r,
  name = 'heatmap_x_axis_title')

# ---- Legend ---------------------------------------------------------------

# Title on a separate row, colour scale below.

legend_layout <- heat_gtable$layout[heat_gtable$layout$name == 'legend',
                                    ,
                                    drop = FALSE]

if (nrow(legend_layout) != 1L) {
  stop('Could not locate the continuous fold-change legend.')
}

legend_grob_index <- which(heat_gtable$layout$name == 'legend')

heat_gtable$grobs[[legend_grob_index]] <- grid::grobTree(
  heat_gtable$grobs[[legend_grob_index]],
  vp = grid::viewport(x = grid::unit(0.5, 'npc') -
                        grid::unit(legend_left_shift_in, 'in'),
                      y = grid::unit(0.5, 'npc') -
                        grid::unit(legend_drop_in, 'in'),
                      clip = 'off'))

# Insert a dedicated title row above the colour bar.

heat_gtable <- gtable::gtable_add_rows(heat_gtable,
                                       grid::unit(0.50, 'in'),
                                       pos = legend_layout$t - 1L)

heat_gtable <- gtable::gtable_add_grob(
  heat_gtable,
  grid::textGrob(
    label = expression(atop("PICRUSt2-predicted", log[10] ~ "fold change")),
    x     = grid::unit(0, 'npc') - grid::unit(legend_left_shift_in, 'in'),
    y     = grid::unit(0.4, 'npc'),
    just  = c('left', 'centre'),
    gp    = grid::gpar(fontsize = font_legend, col = 'black')),
  t = legend_layout$t,
  l = legend_layout$l,
  r = legend_layout$r,
  name = 'fold_change_legend_title',
  clip = 'off')

# ---- Export Figure 3 -------------------------------------------------------

# Measure layout dimensions using a temporary graphics device.

measure_device <- tempfile(fileext = '.pdf')

grDevices::pdf(measure_device, width = 20, height = 20)

grid::grid.newpage()

plot_width_in <- grid::convertWidth(sum(heat_gtable$widths), 'in',
                                    valueOnly = TRUE)

plot_height_in <- grid::convertHeight(sum(heat_gtable$heights), 'in',
                                      valueOnly = TRUE)

grDevices::dev.off()
unlink(measure_device)

if (
  !is.finite(plot_width_in) ||
  !is.finite(plot_height_in) ||
  plot_width_in <= 0 ||
  plot_height_in <= 0
) {
  stop('Could not measure the heatmap layout for tight export.')
}

outfile <- 'Figures/Figure_3.png'

grDevices::png(outfile,
               width  = plot_width_in +  export_left_margin_in +
                 export_right_margin_in,
               height = plot_height_in + export_top_margin_in + export_bottom_margin_in,
               units  = 'in',
               res    = 400,
               bg     = 'white')

grid::grid.newpage()

grid::pushViewport(
  grid::viewport(x      = grid::unit(export_left_margin_in, 'in'),
                 y      = grid::unit(export_bottom_margin_in, 'in'),
                 width  = grid::unit(plot_width_in, 'in'),
                 height = grid::unit(plot_height_in, 'in'),
                 just   = c('left', 'bottom')))

grid::grid.draw(heat_gtable)
grid::popViewport()
grDevices::dev.off()
