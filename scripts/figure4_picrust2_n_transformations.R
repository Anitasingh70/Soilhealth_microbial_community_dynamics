# ============================================================================
# FIGURE 4 | PICRUSt2-inferred nitrogen cycling genes
# Grouped bar graph, Dunn BH letters and nitrogen-cycle schematics
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(FSA)
  library(rcompanion)
  library(ggimage)
})
dir.create('figures', recursive = TRUE, showWarnings = FALSE)
dir.create('tables',  recursive = TRUE, showWarnings = FALSE)
set.seed(123)

# PICRUSt2 output, curated EC annotations and authoritative sample metadata.
ec_path         <- 'data/picrust2.csv'
annotation_path <- 'data/picrust2_n_annotation.csv'
meta_path       <- 'data/meta.csv'
for (f in c(ec_path, annotation_path, meta_path)) {
  if (!file.exists(f)) stop('Missing input: ', f)
}

# TRUE: sample-wise relative EC abundance, using all predicted ECs as denominator.
# Matches the normalization approach used for Figure 3.
# FALSE: original PICRUSt2 inferred EC abundance (not library-size normalised).
normalise_all_ec <- TRUE
control_group <- 'C_R'
group_order <- c('C_R','C_J','C_V', 'N_R','N_J','N_V', 'O_R','O_J','O_V')
pseudocount       <- 1e-6
font_axis_title   <- 26
font_axis_text    <- 18
font_legend       <- 18
font_legend_title <- 26
font_facet        <- 20

group_colours <- c('C_R'='#1b9e77', 'C_J'='#1f78b4', 'C_V'='#d95f02',
                   'N_R'='#e6ab02', 'N_J'='#a6761d', 'N_V'='#666666',
                   'O_R'='#7570b3', 'O_J'='#e7298a', 'O_V'='#66a61e')
# Gene names and EC identifiers come from the annotation CSV.
# Pathway membership and facet ordering are declared below.
gene_pathway <- data.frame(
  Gene = c('nirB/D','nrfA/H','narB','nirA','nirK','norB/C','nosZ',
           'nifD/K/H','amoA','hao'),
  Pathway = c(rep('Dissimilatory nitrate reduction', 2),
              rep('Assimilatory nitrate reduction', 2),
              'Denitrification','Denitrification','Denitrification',
              'Nitrogen fixation',rep('Nitrification', 2)),
  stringsAsFactors = FALSE
)
n_pathway_order <- c('Dissimilatory nitrate reduction',
                     'Assimilatory nitrate reduction', 
                     'Denitrification',
                     'Nitrogen fixation', 
                     'Nitrification')

# Nitrogen-cycle schematic images: preserve positions from the original plot.
pathway_images <- tibble::tribble(
  ~Pathway, ~x_pos, ~y_pos, ~img_size, ~image_path,
  'Dissimilatory nitrate reduction', 1.5, -0.75, 0.36,
    'figures/Dissimilatory nitrate reduction.png',
  'Assimilatory nitrate reduction',  1.5, -0.75, 0.36,
    'figures/Assimilatory nitrate reduction.png',
  'Denitrification',                 2.0, -0.75, 0.585,
    'figures/Denitrification.png',
  'Nitrogen fixation',               1.0, -0.75, 0.218,
    'figures/Nitrogen fixation.png',
  'Nitrification',                   1.5,  0.49, 0.32,
    'figures/Nitrification.png')

missing_images <- pathway_images$image_path[!file.exists(pathway_images$image_path)]
if (length(missing_images)) stop('Missing nitrogen schematic PNG(s):\n',
                                 paste(missing_images, collapse = '\n'))
stopifnot(setequal(pathway_images$Pathway, n_pathway_order),
          !anyDuplicated(pathway_images$Pathway))
pathway_images$Pathway <- factor(pathway_images$Pathway,
                                 levels = n_pathway_order)

# ---- Import EC predictions, annotations and sample metadata -----------------
# Input EC matrix: rows = enzymes, sample columns = PICRUSt2 sample codes.
ec <- utils::read.csv(ec_path, check.names = FALSE, stringsAsFactors = FALSE)
annotation <- utils::read.csv(annotation_path, check.names = FALSE,
                              stringsAsFactors = FALSE)
meta <- utils::read.csv(meta_path, check.names = FALSE,
                        stringsAsFactors = FALSE)

# Select named fields first so blank trailing CSV headings cannot disrupt dplyr.
if (!all(c('function','description') %in% names(ec))) {
  stop('PICRUSt2 input requires function and description columns.')
}
if (!all(c('Function','Description','Gene') %in% names(annotation))) {
  stop('Annotation input requires Function, Description and Gene columns.')
}
if (!all(c('Code','Soiltype','Treatment') %in% names(meta))) {
  stop('Metadata input requires Code, Soiltype and Treatment columns.')
}
annotation <- annotation[, c('Function','Description','Gene'), drop = FALSE]
meta <- meta[, c('Code','Soiltype','Treatment'), drop = FALSE]

# 'function' is a reserved R word, so access this column with [[ ]].
ec[['function']] <- trimws(as.character(ec[['function']]))
ec <- ec[!is.na(ec[['function']]) & nzchar(ec[['function']]), , drop = FALSE]
annotation <- annotation %>%
  dplyr::mutate(dplyr::across(dplyr::everything(), ~trimws(as.character(.x))))
meta <- meta %>%
  dplyr::mutate(dplyr::across(dplyr::everything(), ~trimws(as.character(.x))),
                Group = paste(Soiltype, Treatment, sep = '_'))

if (anyDuplicated(ec[['function']])) stop('Duplicate EC IDs in PICRUSt2 table.')
if (anyNA(annotation$Function) || any(!nzchar(annotation$Function)) ||
    anyDuplicated(annotation$Function) || anyDuplicated(annotation$Gene)) {
  stop('Annotation must have unique, non-empty EC identifiers and gene names.')
}
if (!setequal(annotation$Gene, gene_pathway$Gene)) {
  stop('Annotated genes do not match expected nitrogen pathway labels: ',
       paste(setdiff(annotation$Gene, gene_pathway$Gene), collapse = ', '))
}
missing_ec <- setdiff(annotation$Function, ec[['function']])
if (length(missing_ec)) {
  stop('Annotated EC identifiers absent from PICRUSt2: ',
       paste(missing_ec, collapse = ', '))
}
if (anyNA(meta$Code) || any(!nzchar(meta$Code)) || anyDuplicated(meta$Code)) {
  stop('Missing or duplicate sample identifiers in metadata.')
}

# Join by actual PICRUSt2 sample IDs, not by arbitrary column order.
sample_cols <- grep('^T[0-9]+R[0-9]+$', names(ec), value = TRUE)
if (!length(sample_cols)) stop('No PICRUSt2 sample columns, e.g. T1R1.')
if (!setequal(sample_cols, meta$Code)) {
  stop('PICRUSt2 and metadata sample IDs disagree. Missing in metadata: ',
       paste(setdiff(sample_cols, meta$Code), collapse = ', '),
       '; missing in PICRUSt2: ', paste(setdiff(meta$Code, sample_cols), collapse = ', '))
}
metadata <- meta[match(sample_cols, meta$Code), , drop = FALSE] %>%
  dplyr::rename(sample_id = Code)
if (!identical(metadata$sample_id, sample_cols)) stop('Sample join failed.')
if (!setequal(metadata$Group, group_order) ||
    any(table(factor(metadata$Group, levels = group_order)) != 4L)) {
  stop('Expected exactly four biological replicates in each of nine groups.')
}

# Check and normalise the FULL PICRUSt2 enzyme table before selection.
# This makes each selected EC a fraction of total predicted EC abundance.
ec_matrix <- as.matrix(ec[, sample_cols, drop = FALSE])
storage.mode(ec_matrix) <- 'double'
if (any(!is.finite(ec_matrix)) || any(ec_matrix < 0)) {
  stop('PICRUSt2 EC abundances must be finite, numeric and non-negative.')
}
sample_totals <- colSums(ec_matrix)
if (any(sample_totals <= 0)) stop('At least one sample has zero total EC abundance.')

if (normalise_all_ec) {
  ec_matrix <- sweep(ec_matrix, 2, sample_totals, '/')
}

# Strict annotation-driven EC selection, retaining the expected gene order.
annotation <- annotation %>%
  dplyr::left_join(gene_pathway, by = 'Gene') %>%
  dplyr::mutate(Gene = factor(Gene, levels = gene_pathway$Gene)) %>%
  dplyr::arrange(Gene)
if (anyNA(annotation$Pathway)) stop('Unmapped pathway in annotations.')
selected_rows <- match(annotation$Function, ec[['function']])
selected_matrix <- ec_matrix[selected_rows, , drop = FALSE]
rownames(selected_matrix) <- as.character(annotation$Gene)

# A long table with the selected EC values and explicit sample/group identity.
nitrogen_long <- as.data.frame(selected_matrix, check.names = FALSE) %>%
  tibble::rownames_to_column('Gene') %>%
  tidyr::pivot_longer(cols = dplyr::all_of(sample_cols),
                      names_to = 'sample_id', values_to = 'gene_count') %>%
  dplyr::left_join(metadata, by = 'sample_id') %>%
  dplyr::left_join(annotation %>%
    dplyr::mutate(Gene = as.character(Gene)) %>%
    dplyr::select(Gene, Function, Description, Pathway), by = 'Gene') %>%
  dplyr::mutate(Group = factor(Group, levels = group_order))
if (anyNA(nitrogen_long$Group) || anyNA(nitrogen_long$Pathway) ||
    any(!is.finite(nitrogen_long$gene_count))) {
  stop('Unmatched metadata, pathway, or missing EC abundance.')
}

utils::write.csv(annotation %>% dplyr::mutate(Gene = as.character(Gene)),
                 'tables/Figure_4_selected_EC_annotation.csv',
                 row.names = FALSE)
utils::write.csv(metadata, 'tables/Figure_4_sample_metadata.csv',
                 row.names = FALSE)
utils::write.csv(data.frame(sample_id = sample_cols,
                            total_EC_abundance = sample_totals),
                 'tables/Figure_4_total_EC_abundance.csv', row.names = FALSE)
utils::write.csv(nitrogen_long, 'tables/Figure_4_selected_EC_abundances.csv',
                 row.names = FALSE)

# The original non-parametric tests below are applied to the chosen
# abundance scale (relative abundance by default), not plotted log10 FCs.

# ---- Kruskal-Wallis and Dunn's tests (same methods as original) ------------
kw_results <- nitrogen_long %>%
  dplyr::group_by(Pathway, Gene) %>%
  dplyr::summarise(kw_pvalue = stats::kruskal.test(gene_count ~ Group)$p.value,
                   .groups = 'drop') %>%
  dplyr::mutate(p_adj = stats::p.adjust(kw_pvalue, method = 'BH'))
utils::write.csv(kw_results, 'tables/Figure_4_KruskalWallis_BH.csv', row.names = FALSE)

dunn_results <- nitrogen_long %>%
  dplyr::group_by(Pathway, Gene) %>%
  dplyr::group_modify(~ FSA::dunnTest(gene_count ~ Group, data = .x,
                                      method = 'bh')$res) %>%
  dplyr::ungroup()
dunn_sig <- dunn_results %>% dplyr::filter(P.adj < 0.05)
utils::write.csv(dunn_results, 'tables/Figure_4_Dunn_all.csv', row.names = FALSE)
utils::write.csv(dunn_sig, 'tables/Figure_4_Dunn_significant.csv', row.names = FALSE)

letter_df <- dunn_results %>%
  dplyr::mutate(Comparison = gsub(' - ', '-', Comparison, fixed = TRUE)) %>%
  dplyr::group_by(Pathway, Gene) %>%
  dplyr::group_modify(~ rcompanion::cldList(P.adj ~ Comparison,
                                            data = .x, threshold = 0.05)) %>%
  dplyr::ungroup() %>%
  dplyr::rename(Letters = Letter)

# ---- Model-free group summaries and figure --------------------------------
n_summary <- nitrogen_long %>%
  dplyr::group_by(Pathway, Gene, Group) %>%
  dplyr::summarise(mean_count = mean(gene_count, na.rm = TRUE),
                   se = stats::sd(gene_count, na.rm = TRUE) / sqrt(sum(!is.na(gene_count))),
                   .groups = 'drop') %>%
  dplyr::group_by(Pathway, Gene) %>%
  dplyr::mutate(CR_mean = mean_count[Group == control_group],
                CR_mean = ifelse(is.na(CR_mean) | CR_mean == 0,
                                 pseudocount, CR_mean),
                fold_change = mean_count / CR_mean,
                log10_FC = log10(pmax(fold_change, pseudocount))) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(se_FC = se / CR_mean,
                ymin = log10(pmax(fold_change - se_FC, pseudocount)),
                ymax = log10(pmax(fold_change + se_FC, pseudocount))) %>%
  dplyr::left_join(letter_df, by = c('Pathway', 'Gene', 'Group')) %>%
  dplyr::mutate(label_y = ifelse(log10_FC >= 0, ymax + 0.05, ymin - 0.05),
                Pathway = factor(Pathway, levels = n_pathway_order),
                Gene = factor(Gene, levels = gene_pathway$Gene),
                Group = factor(Group, levels = group_order))

theme_figure <- ggplot2::theme_bw(base_size = 18) +
  ggplot2::theme(
    axis.title = ggplot2::element_text(size = font_axis_title, colour = 'black'),
    axis.text = ggplot2::element_text(size = font_axis_text, colour = 'black'),
    legend.title = ggplot2::element_text(size = font_legend_title),
    legend.text = ggplot2::element_text(size = font_legend),
    strip.text = ggplot2::element_text(size = font_facet),
    panel.border = ggplot2::element_rect(colour = 'black', fill = NA, linewidth = 0.6),
    panel.grid = ggplot2::element_blank())

p_nitrogen <- ggplot2::ggplot(n_summary,
    ggplot2::aes(x = Gene, y = log10_FC, fill = Group)) +
  ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.7) +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = ymin, ymax = ymax),
    position = ggplot2::position_dodge(width = 0.8), width = 0.25) +
  ggplot2::geom_hline(yintercept = 0, linetype = 'dashed') +
  ggplot2::geom_text(ggplot2::aes(y = label_y, label = Letters),
    position = ggplot2::position_dodge(width = 0.8),
    size = 4.5, fontface = 'bold', na.rm = TRUE) +
  ggimage::geom_image(data = pathway_images,
    ggplot2::aes(x = x_pos, y = y_pos, image = image_path, size = img_size),
    inherit.aes = FALSE, by = 'width') +
  ggplot2::scale_size_identity() +
  ggplot2::facet_grid(~Pathway, scales = 'free_x', space = 'free_x', drop = FALSE,
    labeller = ggplot2::labeller(Pathway = c(
      'Dissimilatory nitrate reduction' = 'Dissimilatory\nnitrate reduction',
      'Assimilatory nitrate reduction' = 'Assimilatory\nnitrate reduction',
      'Denitrification' = 'Denitrification',
      'Nitrogen fixation' = 'Nitrogen\nfixation',
      'Nitrification' = 'Nitrification'))) +
  ggplot2::scale_y_continuous(
    breaks = c(-1.5, -1.25, -1, -0.75, -0.5, -0.25, 0, 0.25, 0.5, 0.75),
    expand = ggplot2::expansion(mult = c(0.02, 0.08)))+
  ggplot2::coord_cartesian(ylim = c(-1.55, 0.75)) +
  ggplot2::scale_fill_manual(values = group_colours, limits = group_order,
                              breaks = group_order,
                              name = 'Soil type ×\nTreatment') +
  ggplot2::labs(x = 'Gene',
                y = expression(
                  'Relative predicted EC abundance (' * log[10] * ' fold change)'))+
  theme_figure +
  ggplot2::theme(axis.text.x = ggplot2::element_text(
    angle = 45, hjust = 1, face = 'italic'),
    strip.text = ggplot2::element_text(face = 'bold'))

# ---- Export Figure 4 -------------------------------------------------------
ggplot2::ggsave('figures/Figure_4.png', p_nitrogen,
                width = 20, height = 10, dpi = 600, bg = 'white')
print(p_nitrogen)

writeLines(capture.output(sessionInfo()), 'tables/Figure_4_sessionInfo.txt')
