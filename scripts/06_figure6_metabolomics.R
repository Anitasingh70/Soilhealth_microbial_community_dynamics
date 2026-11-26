# -----------------------------------------------------------------------------
# FIGURE 6 | LC-MS feature counts and metabolomic heatmap
# -----------------------------------------------------------------------------

source('scripts/00_common.R')

# ---- Settings ----------------------------------------------------------------

min_mz           <- 80
max_mz           <- 1000
min_rt           <- 1
max_rt           <- 25
rating_cut       <- 4
blank_ratio      <- 5
min_rated        <- 12L

# Near-duplicate criteria (all three must be met)
duplicate_ppm     <- 5
duplicate_rt      <- 0.05
duplicate_r       <- 0.95

alpha             <- 0.05
n_heat            <- 30L

# ---- Figure typography | visually aligned with Figure 1 ----------------------

base_font_size    <- 22
axis_title_size   <- 27
axis_text_size    <- 20
row_label_size    <- 19
legend_title_size <- 20
legend_text_size  <- 19
panel_tag_size    <- 30

theme_common <- theme(
  text         = element_text(size = base_font_size),
  axis.title   = element_text(size = axis_title_size,   colour = 'black'),
  axis.text    = element_text(size = axis_text_size,    colour = 'black'),
  legend.title = element_text(size = legend_title_size, colour = 'black'),
  legend.text  = element_text(size = legend_text_size,  colour = 'black'),
  plot.tag     = element_text(size = panel_tag_size, face = 'plain'),
  panel.grid   = element_blank())

# ---- Read LC-MS data and match experimental samples ---------------------------

raw <- read.csv('data/metabolomics.csv', check.names = FALSE,
                fileEncoding = 'CP1252', stringsAsFactors = FALSE)
raw$FeatureID <- sprintf('LCMS_%04d', seq_len(nrow(raw)))

# Extract sample names from the Compound Discoverer column headings.
area_cols  <- grep('^Area: .*\\.raw \\(F[0-9]+\\)$', names(raw), value = TRUE)
area_ids   <- sub('^Area: (.*)\\.raw \\(F[0-9]+\\)$', '\\1', area_cols)
sample_ids <- area_ids[grepl('^T[1-9]R[12]$', area_ids)]
blank_id   <- area_ids[toupper(area_ids) %in% c('BLANK', 'W')]
stopifnot(length(sample_ids) == 18L, length(blank_id) == 1L,
          !anyDuplicated(area_ids))

# Convert numeric columns without replacing missing values with zero.
num <- function(x) as.numeric(gsub(',', '', trimws(as.character(x)), fixed = TRUE))
make_matrix <- function(cols, ids) {
  stopifnot(all(cols %in% names(raw)))
  x <- vapply(raw[cols], num, numeric(nrow(raw)))
  dimnames(x) <- list(raw$FeatureID, ids)
  x
}

sample_cols <- area_cols[match(sample_ids, area_ids)]
pot         <- make_matrix(sample_cols, sample_ids)
ratings     <- make_matrix(sub('^Area:', 'Peak Rating:', sample_cols), sample_ids)
blank       <- num(raw[[area_cols[match(blank_id, area_ids)]]])
stopifnot(!any(pot < 0, na.rm = TRUE), !any(blank < 0, na.rm = TRUE))

m <- read_meta()
m <- m[match(sample_ids, m$Code), , drop = FALSE]
stopifnot(identical(as.character(m$Code), sample_ids),
          !anyNA(m[, c('Soiltype', 'Treatment', 'Group')]),
          all(table(m$Soiltype, m$Treatment) == 2L),
          all(table(m$Group) == 2L), 'C_R' %in% levels(m$Group))

# ---- Analytical filtering ----------------------------------------------------

qc <- data.frame(FeatureID          = raw$FeatureID,
                 Name               = trimws(raw$Name),
                 Formula            = raw$Formula,
                 mz                 = num(raw[['m/z']]),
                 RT_min             = num(raw[['RT [min]']]),
                 Reference_Ion      = raw[['Reference Ion']],
                 MS2                = raw$MS2,
                 mzCloud_Best_Match = num(raw[['mzCloud Best Match']]),
                 mzCloud_Confidence = num(raw[['mzCloud Best Match Confidence']]),
                 mzCloud_Source     = raw[['Annot. Source: mzCloud Search']],
                 Blank_area         = blank)

# Both replicates of at least one soil-amendment combination must pass
# BOTH the peak-rating and blank criteria. Ratings are a quality proxy,
# not confirmation that a peak was originally detected.
valid_area  <- is.finite(pot) & pot > 0
valid_blank <- is.finite(blank) & blank >= 0
rating_ok   <- is.finite(ratings) & ratings >= rating_cut
blank_ok    <- sweep(pot, 1, blank_ratio * blank, '>')
blank_ok[is.na(blank_ok)] <- FALSE
blank_ok    <- blank_ok & valid_area & valid_blank
good        <- rating_ok & blank_ok

cells  <- split(seq_len(ncol(pot)), m$Group)
paired <- vapply(cells, function(j) {
  rowSums(good[, j, drop = FALSE]) == 2L
}, logical(nrow(pot)))

qc <- qc %>%
  mutate(Pass_mz = is.finite(mz) & between(mz, min_mz, max_mz),
         Pass_rt = is.finite(RT_min) & between(RT_min, min_rt, max_rt),
         N_rating_pass       = rowSums(rating_ok),
         N_blank_pass        = rowSums(blank_ok),
         N_quality_and_blank = rowSums(good),
         N_paired_cells      = rowSums(paired),
         Pass_complete       = rowSums(valid_area) == ncol(pot) & valid_blank,
         Pass_variance       = apply(pot, 1, function(x) {
           all(is.finite(x) & x > 0) && sd(log10(x)) > 0
         }),
         Pass_QC = Pass_mz & Pass_rt & Pass_complete & Pass_variance &
           N_paired_cells >= 1L & N_rating_pass >= min_rated,
         PQN_reference_initial = Pass_QC & N_quality_and_blank == ncol(pot))

candidate_ids   <- qc$FeatureID[qc$Pass_QC]
ref_ids_initial <- qc$FeatureID[qc$PQN_reference_initial]
stopifnot(length(candidate_ids) >= 2L)

# ---- PQN normalisation and near-duplicate filtering ---------------------------

# Calculate sample-specific median quotient factors from the strict reference
# subset. This assumes most reference signals do not shift together biologically.
calculate_pqn <- function(ids) {
  stopifnot(length(ids) >= 10L)
  x <- t(pot[ids, , drop = FALSE])
  ref <- apply(x, 2, median)
  factors <- apply(sweep(x, 2, ref, '/'), 1, median)
  factors <- factors / median(factors)
  stopifnot(all(is.finite(factors) & factors > 0))
  factors
}

# Provisional PQN is used only to identify near-duplicates.
pqn_initial <- calculate_pqn(ref_ids_initial)
log_initial <- log10(sweep(t(pot[candidate_ids, , drop = FALSE]),
                           1, pqn_initial, '/'))

# Rank candidates by analytical quality, not significance or annotation.
qc$Median_peak_rating <- apply(ratings, 1, function(x) {
  x <- x[is.finite(x)]
  if (length(x)) median(x) else NA_real_
})
qc$Median_sample_blank_ratio <- NA_real_
qc$Median_sample_blank_ratio[qc$Pass_QC] <- vapply(which(qc$Pass_QC),
  function(i) median(pot[i, ] / blank[i]), numeric(1))

candidates <- qc %>% filter(Pass_QC)
rank_order <- with(candidates, order(-N_rating_pass, -N_quality_and_blank,
                                   -Median_peak_rating, -Median_sample_blank_ratio,
                                   FeatureID, na.last = TRUE))

# Identify pairs meeting all three similarity criteria.
# Symmetric ppm difference: mass difference / mean mass * 1e6.
mass_diff <- 1e6 * abs(outer(candidates$mz, candidates$mz, '-')) /
  (outer(candidates$mz, candidates$mz, '+') / 2)
rt_diff <- abs(outer(candidates$RT_min, candidates$RT_min, '-'))
r <- suppressWarnings(cor(log_initial, method = 'pearson'))
near_duplicate <- mass_diff <= duplicate_ppm & rt_diff <= duplicate_rt &
  is.finite(r) & r >= duplicate_r
diag(near_duplicate) <- FALSE

# Keep the highest-quality available feature; exclude only direct matches.
# A-B and B-C matches do not automatically imply an A-C match.
representative <- rep(NA_character_, length(candidate_ids))
for (i in rank_order) {
  if (!is.na(representative[i])) next
  representative[i] <- candidate_ids[i]
  representative[near_duplicate[i, ] & is.na(representative)] <- candidate_ids[i]
}
keep <- representative == candidate_ids
rep_index <- match(representative, candidate_ids)
removed <- which(!keep)
stopifnot(!anyNA(representative),
          !any(near_duplicate[keep, keep, drop = FALSE]),
          all(keep[rep_index[removed]]),
          all(near_duplicate[cbind(removed, rep_index[removed])]))

# Record all exclusions and representative comparisons in the final table.
duplicate_decisions <- data.frame(
  FeatureID                 = candidate_ids,
  Quality_rank              = match(seq_along(candidate_ids), rank_order),
  Representative_ID         = representative,
  Excluded_near_duplicate   = !keep,
  Mass_difference_ppm       = mass_diff[cbind(seq_along(candidate_ids), rep_index)],
  RT_difference_min         = rt_diff[cbind(seq_along(candidate_ids), rep_index)],
  Pearson_r_provisional_PQN = r[cbind(seq_along(candidate_ids), rep_index)])

qc <- left_join(qc, duplicate_decisions, by = 'FeatureID') %>%
  mutate(Excluded_near_duplicate = coalesce(Excluded_near_duplicate, FALSE),
         PQN_reference = PQN_reference_initial & !Excluded_near_duplicate)

# Recalculate PQN once, after removing redundant reference features.
ref_ids  <- qc$FeatureID[qc$PQN_reference]
pqn      <- calculate_pqn(ref_ids)
selected <- candidate_ids[keep]
logmat   <- log10(sweep(t(pot[selected, , drop = FALSE]), 1, pqn, '/'))
stopifnot(all(is.finite(logmat)))

# Final matrix: use the same features in every statistical analysis.
post_sd  <- apply(logmat, 2, sd)
selected <- names(post_sd)[is.finite(post_sd) & post_sd > 0]
logmat   <- logmat[, selected, drop = FALSE]
stopifnot(length(selected) >= 2L,
          identical(rownames(logmat), as.character(m$Code)))

qc$Retain_primary <- qc$FeatureID %in% selected
qc$SD_post_PQN    <- unname(post_sd[qc$FeatureID])
qc$Representative_retained <- ifelse(is.na(qc$Representative_ID), NA,
                                     qc$Representative_ID %in% selected)
if (any(qc$Excluded_near_duplicate & !qc$Representative_retained, na.rm = TRUE))
  warning('A near-duplicate representative became constant after final PQN.')
qc$QC_status <- case_when(!qc$Pass_QC ~ 'Failed analytical QC',
                          qc$Excluded_near_duplicate ~ 'Excluded near-duplicate',
                          !qc$Retain_primary ~ 'Zero variance after PQN',
                          TRUE ~ 'Retained')

cat('Exported features:', nrow(qc), '\n',
    'Passed analytical QC:', length(candidate_ids), '\n',
    'Near-duplicate pairs:', sum(near_duplicate) / 2, '\n',
    'Excluded near-duplicates:', sum(!keep), '\n',
    'Final primary features:', length(selected), '\n',
    'PQN reference features:', length(ref_ids_initial), '->', length(ref_ids), '\n')
print(data.frame(Code = m$Code, PQN_initial = pqn_initial, PQN_final = pqn))

# ---- Two-way ANOVA and within-soil amendment contrasts ------------------------

models <- setNames(lapply(selected, function(id) {
  d   <- m
  d$Y <- logmat[, id]
  lm(Y ~ Soiltype * Treatment, data = d)
}), selected)

stats   <- bind_rows(lapply(selected, function(id) {
  mod   <- models[[id]]
  a     <- anova(mod)
  terms <- c('Soiltype', 'Treatment', 'Soiltype:Treatment')
  ss    <- sum(a[['Sum Sq']])
  p     <- a[terms, 'Pr(>F)']
  eta   <- a[terms, 'Sum Sq'] / ss
  # Do not report F-test p-values if residual variation is effectively zero.
  if (!is.finite(ss) || ss <= 0 || !is.finite(a['Residuals', 'Mean Sq']) ||
      a['Residuals', 'Mean Sq'] <= .Machine$double.eps * ss) p[] <- NA_real_
  data.frame(FeatureID   = id,
             p_history   = p[1], p_amendment = p[2], p_interaction = p[3],
             eta_history = eta[1], eta_amendment = eta[2], eta_interaction = eta[3],
             Residual_df = df.residual(mod), Residual_SD = sigma(mod))
})) %>%
  mutate(q_history       = p.adjust(p_history, 'BH', n = length(selected)),
         q_amendment     = p.adjust(p_amendment, 'BH', n = length(selected)),
         q_interaction   = p.adjust(p_interaction, 'BH', n = length(selected)),
         Sig_history     = !is.na(q_history) & q_history < alpha,
         Sig_amendment   = !is.na(q_amendment) & q_amendment < alpha,
         Sig_interaction = !is.na(q_interaction) & q_interaction < alpha,
         Significant_any = Sig_history | Sig_amendment | Sig_interaction,
         min_q = pmin(q_history, q_amendment, q_interaction, na.rm = TRUE)) %>%
  arrange(min_q, FeatureID)

# Compare J and V against R within each soil. BH across all six contrasts
# for every retained feature; confidence intervals are ordinary 95% intervals.
contrasts <- bind_rows(lapply(selected, function(id) {
  mod <- models[[id]]
  e   <- emmeans::emmeans(mod, ~ Treatment | Soiltype)
  ct  <- emmeans::contrast(e, method = 'trt.vs.ctrl',
                          ref = match('R', levels(m$Treatment)), adjust = 'none')
  z   <- as.data.frame(summary(ct, infer = c(TRUE, TRUE), adjust = 'none'))
  if (!is.finite(sigma(mod)) || sigma(mod) <= sqrt(.Machine$double.eps))
    z$p.value[] <- NA_real_
  z %>% transmute(FeatureID = id, 
                  Soiltype = as.character(Soiltype),
                  Contrast = sub(' - ', '_vs_', contrast, fixed = TRUE),
                  Log10_ratio = estimate, 
                  SE = SE, 
                  df = df,
                  Lower95 = lower.CL, 
                  Upper95 = upper.CL, 
                  p = p.value)
})) %>%
  mutate(q_BH = p.adjust(p, 'BH', n = 6L * length(selected)),
         Geometric_mean_ratio = 10^Log10_ratio,
         Significant = !is.na(q_BH) & q_BH < alpha)

# ---- Within-soil amendment response summary ---------------------------------

# These are the existing J-versus-R and V-versus-R comparisons, with BH
# correction across all six contrasts for every retained LC-MS feature.
# A positive log10 ratio means greater PQN-normalised signal than R within
# the same soil history; a negative ratio means lower signal.
# Features can contribute to both contrasts within one soil, so the summary
# by soil below counts distinct features to avoid double counting.
within_soil_feature_summary <- contrasts %>%
  dplyr::group_by(Soiltype, Contrast) %>%
  dplyr::summarise(
    N_tested = dplyr::n(),
    N_higher_than_R = sum(Significant & Log10_ratio > 0, na.rm = TRUE),
    N_lower_than_R = sum(Significant & Log10_ratio < 0, na.rm = TRUE),
    N_significant = sum(Significant, na.rm = TRUE),
    .groups = 'drop') %>%
  dplyr::mutate(Soil_history = dplyr::recode(Soiltype,
                                             C = 'Conventional',
                                             N = 'Natural',
                                             O = 'Organic'),
                FDR_threshold = alpha) %>%
  dplyr::select(Soiltype, Soil_history, Contrast, N_tested,
                N_higher_than_R, N_lower_than_R, N_significant, FDR_threshold)

within_soil_unique_summary <- contrasts %>%
  dplyr::filter(Significant) %>%
  dplyr::group_by(Soiltype) %>%
  dplyr::summarise(
    N_distinct_significant_features = dplyr::n_distinct(FeatureID),
    N_significant_contrasts = dplyr::n(),
    .groups = 'drop') %>%
  dplyr::right_join(data.frame(Soiltype = as.character(levels(m$Soiltype))),
                    by = 'Soiltype') %>%
  dplyr::mutate(
    dplyr::across(c(N_distinct_significant_features, N_significant_contrasts),
                  ~ tidyr::replace_na(.x, 0L)),
    Soil_history = dplyr::recode(Soiltype,
                                 C = 'Conventional',
                                 N = 'Natural',
                                 O = 'Organic')) %>%
  dplyr::select(Soiltype, Soil_history,
                N_distinct_significant_features, N_significant_contrasts)

write_tbl(within_soil_feature_summary,
          'Figure_6_within_soil_amendment_feature_summary.csv')
write_tbl(within_soil_unique_summary,
          'Figure_6_within_soil_unique_feature_summary.csv')
write_tbl(dplyr::filter(contrasts, Significant),
          'Figure_6_within_soil_significant_feature_contrasts.csv')

cat('\nLC-MS significant feature changes within each soil history (vs R):\n')
print(within_soil_feature_summary, row.names = FALSE)
cat('\nDistinct features with at least one significant amendment contrast:\n')
print(within_soil_unique_summary, row.names = FALSE)

# ---- Multivariate analysis ---------------------------------------------------

# PCA and Euclidean PERMANOVA use the same log10 PQN matrix, without scaling.
pca <- prcomp(logmat, center = TRUE, scale. = FALSE)
ve  <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_scores <- data.frame(m[, c('Code', 'Soiltype', 'Treatment', 'Group')],
                         PC1 = pca$x[, 1], 
                         PC2 = pca$x[, 2])
p_pca <- ggplot(pca_scores, 
                aes(PC1, PC2, colour = Soiltype, shape = Treatment)) +
  geom_point(size = 2) + 
  geom_text(aes(label = Code), vjust = -0.8, show.legend = FALSE, size = 3) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour="grey", linetype = "dashed") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour="grey", linetype = "dashed") +
  coord_equal(xlim = c(-7, 16), ylim = c(-7, 4)) +
  labs(x = sprintf('PC1 (%.1f%%)', ve[1]), 
       y = sprintf('PC2 (%.1f%%)', ve[2])) +
  theme_fig()
p_pca

# ---- Multivariate analysis for Figure 2 --------------------------------------

# Euclidean distances on log10 PQN-normalised peak areas
# Ensure sample order matches metadata
stopifnot(identical(rownames(logmat), as.character(m$Code)))

d <- dist(logmat)

# Factorial PERMANOVA: Soiltype * Treatment
set.seed(123)
per <- fit_permanova(d, m, 'Metabolomic profile', 9999)

# Export PERMANOVA results for Figure 2
write_tbl(as.data.frame(per$raw) %>%
            tibble::rownames_to_column('Term'),
          'Figure_6_PERMANOVA.csv')

# Display results
print(per$raw)
print(per$table)

# Assess multivariate dispersion for the two main factors in PERMANOVA.
# The same Euclidean distance matrix is used. Median-based centroids reduce
# sensitivity to outliers; bias adjustment helps with the small group sizes.
# PERMDISP detects variation in within-group dispersion, not a main effect
# on group centroids. It does not independently test factorial interactions.
set.seed(123)
disp_factors <- c('Soiltype', 'Treatment')
disp_results <- lapply(disp_factors, function(factor_name) {
  group <- droplevels(factor(m[[factor_name]]))
  bd <- vegan::betadisper(d, group, type = 'median', bias.adjust = TRUE)
  pt <- vegan::permutest(bd, permutations = 9999)
  test_tab <- as.data.frame(pt$tab)

  test <- data.frame(Factor       = factor_name,
                     Df_between   = test_tab$Df[1],
                     Df_within    = test_tab$Df[2],
                     F            = test_tab$F[1],
                     p            = test_tab[['Pr(>F)']][1],
                     Permutations = 9999L,
                     Method       = 'Spatial median, bias-adjusted')

  distances <- data.frame(Code   = as.character(m$Code),
                          Factor = factor_name,
                          Level  = as.character(group),
                          Distance_to_spatial_median = as.numeric(bd$distances))

  group_summary <- distances %>%
    dplyr::group_by(Factor, Level) %>%
    dplyr::summarise(n = dplyr::n(),
                     Mean_distance = mean(Distance_to_spatial_median),
                     SD_distance = stats::sd(Distance_to_spatial_median),
                     SE_distance = SD_distance / sqrt(n),
                     .groups = 'drop')

  list(test = test, distances = distances, group_summary = group_summary)
})

disp               <- dplyr::bind_rows(lapply(disp_results, `[[`, 'test'))
disp_distances     <- dplyr::bind_rows(lapply(disp_results, `[[`, 'distances'))
disp_group_summary <- dplyr::bind_rows(lapply(disp_results, `[[`, 'group_summary'))

print(disp, row.names = FALSE)
print(disp_group_summary, row.names = FALSE)
write_tbl(disp, 'Figure_6_PERMDISP.csv')
write_tbl(disp_distances, 'Figure_6_PERMDISP_sample_distances.csv')
write_tbl(disp_group_summary, 'Figure_6_PERMDISP_group_summary.csv')

if (any(disp$p < alpha, na.rm = TRUE)) {
  warning('LC-MS PERMDISP is significant for at least one factor; ',
          'interpret corresponding PERMANOVA terms with dispersion in mind.')
}

# ---- Proposed compound annotations -------------------------------------------

ann <- read.csv('data/metabolite_annotation.csv',
                check.names = FALSE,
                fileEncoding = 'CP1252',
                stringsAsFactors = FALSE)

# Prepare annotation table
ann <- ann %>%
  transmute(Name       = trimws(`Compound Name`),
            ShortLabel = trimws(ShortLabel),
            Class      = trimws(Class))

# Ensure each compound name has only one annotation
stopifnot(!anyDuplicated(ann$Name))

# Remove existing annotation columns before joining
qc <- qc %>%
  dplyr::select(-any_of(c('ShortLabel', 
                          'Class', 
                          'Figure_label'))) %>%
  left_join(ann, by = 'Name') %>%
  mutate(
    # Use original compound name if no short label is available
    ShortLabel = ifelse(is.na(ShortLabel) | !nzchar(ShortLabel),
                        Name,
                        ShortLabel),
    
    # Assign unclassified features to Unknown
    Class = ifelse(is.na(Class) | !nzchar(Class) |
                     tolower(Class) %in% c('unknown', 'unclassified', 'na', 'n/a'),
                   'Unknown',
                   Class),
    
    # Use m/z and retention time for unannotated features
    Figure_label = ifelse(is.na(ShortLabel) | !nzchar(ShortLabel) |
                            tolower(ShortLabel) %in% c('unknown', 'unannotated',
                                                       'unannotated feature', 'na', 'n/a'),
                          
                          sprintf('%s | m/z %.4f, RT %.2f',
                                  FeatureID, mz, RT_min),
                          
                          paste0(ShortLabel, ' [', FeatureID, ']')))

# ---- Figure 6A: number of significant features --------------------------------

counts <- data.frame(Effect = factor(c('Soil history', 'Amendment', 'Interaction'),
                                     levels = c('Soil history', 'Amendment', 'Interaction')),
                     N      = c(sum(stats$Sig_history),
                                sum(stats$Sig_amendment),
                                sum(stats$Sig_interaction)))

print(counts, row.names = FALSE)

a <- ggplot(counts, aes(Effect, N, fill = Effect)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = N), vjust = -0.4, size = 6.2) +
  scale_fill_manual(values = c('Soil history' = '#0072B2',
                               'Amendment'    = '#E69F00',
                               'Interaction'  = '#7B3294'),
                    guide = 'none') +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(x   = NULL,
       y   = 'FDR-significant LC-MS features',
       tag = 'A') +
  theme_fig() +
  theme_common +
  theme(legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1))
a

# ---- Figure 6B: top significant features grouped by chemical class ------------

# Mean log10 differences equal log10 ratios of geometric mean PQN areas.
means <- vapply(levels(m$Group), function(g) {
  colMeans(logmat[m$Group == g, , drop = FALSE])
}, numeric(length(selected)))
rownames(means) <- selected
ratios <- sweep(means, 1, means[, 'C_R'], '-')

# Select the same top 30 significant features BEFORE grouping by class.
# The statistical ranking is retained separately from the display order.
heat_features <- stats %>%
  filter(Significant_any) %>%
  arrange(min_q, FeatureID) %>%
  head(n_heat) %>%
  mutate(Significance_rank = row_number()) %>%
  left_join(qc, by = 'FeatureID')

class_colours <- c('Carbohydrates'                   = '#264653',
                   'Heterocyclic Compounds'          = '#4F9B8F',
                   'Lipids and lipid-like molecules' = '#92B082',
                   'Others'                          = '#E3c578',
                   'Peptides / Amino Acids'          = '#e8a66c',
                   'Polyphenols'                     = '#d87659',
                   'Terpenoids'                      = '#547659',
                   'Glycosides'                      = '#FFD92F',
                   'Polyketides'                     = '#80B1D3',
                   'Unknown'                         = '#D9D9D9')

# Class order from top to bottom
class_order <- c('Carbohydrates',
                 'Heterocyclic Compounds',
                 'Lipids and lipid-like molecules',
                 'Others',
                 'Peptides / Amino Acids', 
                 'Polyphenols',
                 'Terpenoids',
                 'Glycosides', 
                 'Polyketides', 
                 'Unknown')

# Accommodate any additional annotation classes.
extra_classes <- setdiff(unique(heat_features$Class), class_order)
if (length(extra_classes)) {
  class_order <- c(class_order, extra_classes)
  class_colours <- c(class_colours,
    setNames(grDevices::hcl.colors(length(extra_classes), 'Dark 3'), extra_classes))
}

# Group rows by class; retain significance ranking within each class.
heat_features <- heat_features %>%
  mutate(Class = factor(Class, levels = class_order)) %>%
  arrange(Class, Significance_rank) %>%
  mutate(Row = n() - row_number() + 1L)

heat_ids <- heat_features$FeatureID

if (length(heat_ids)) {

  # The heatmap and class strip share exactly the same numeric row positions.
  n_rows <- length(heat_ids)
  # Reserve the SAME extra vertical space in the heatmap and adjacent class
  # strip, so their feature rows stay aligned when adding the annotation.
  row_limits <- c(0.5, n_rows + 1.7)
  soil_strip_y <- n_rows + 0.77
  soil_label_y <- n_rows + 1.26

  soil_strip <- m %>%
    dplyr::distinct(Group, Soiltype) %>%
    dplyr::mutate(Group = factor(as.character(Group), levels = groups)) %>%
    dplyr::arrange(Group)
  stopifnot(nrow(soil_strip) == length(groups),
            !anyNA(soil_colors[as.character(soil_strip$Soiltype)]))

  soil_history_labels <- data.frame(Group = factor(groups[c(2, 5, 8)], levels = groups),
                                    Label = c('Conventional', 'Natural', 'Organic'))

  heat <- data.frame(FeatureID = heat_ids,
                     ratios[heat_ids, , drop = FALSE],
                     check.names = FALSE) %>%
    pivot_longer(-FeatureID, names_to = 'Group', values_to = 'Log10_ratio') %>%
    left_join(heat_features %>% dplyr::select(FeatureID, Row), by = 'FeatureID') %>%
    mutate(Group = factor(Group, levels = levels(m$Group)))

  # Display-only labels: retain original class names for data and colours.
  class_display_labels <- c('Heterocyclic Compounds' = 'Heterocyclic\ncompounds',
                            'Lipids and lipid-like molecules' = 'Lipids &\nlipid-like\nmolecules',
                            'Peptides / Amino Acids' = 'Peptides /\namino acids')

  # One class label at the midpoint of each contiguous block of rows.
  class_labels <- heat_features %>%
    group_by(Class) %>%
    summarise(Row = mean(Row), .groups = 'drop') %>%
    mutate(Label = vapply(as.character(Class), function(x) {
      if (x %in% names(class_display_labels)) {
        unname(class_display_labels[[x]])
      } else {
        paste(strwrap(x, width = 23), collapse = '\n')
      }
    }, character(1))) %>%
    arrange(Row)

  # Explicit feature labels, ordered from bottom to top for the numeric axis.
  feature_labels <- heat_features %>% arrange(Row)

  lim <- max(abs(heat$Log10_ratio))
  if (!is.finite(lim) || lim == 0) lim <- 1

  # ---- Chemical class annotation strip ---------------------------------------

  b_class <- ggplot(heat_features, aes(x = 1, y = Row, fill = Class)) +
    geom_tile(colour = 'grey80', linewidth = 0.3, width = 1, height = 1) +
    scale_x_continuous(limits = c(0.5, 1.5), expand = c(0, 0)) +
    scale_y_continuous(limits = row_limits, expand = c(0, 0),
                       breaks = class_labels$Row, labels = class_labels$Label) +
    scale_fill_manual(values  = class_colours, guide = 'none') +
    labs(tag = 'B') +
    theme_void(base_size = base_font_size) +
    theme(axis.text.y.left = element_text(size  = row_label_size,
                                         colour = 'black', 
                                         hjust  = 1,
                                         margin = margin(r = 5)),
          axis.ticks.y = element_blank(),
          plot.tag = element_text(size = panel_tag_size, face = 'plain'),
          plot.margin = margin(5.5, 0, 5.5, 0))

  # ---- Main heatmap ----------------------------------------------------------

  b <- ggplot(heat, aes(Group, Row, fill = Log10_ratio)) +
    geom_tile(colour = 'grey80', linewidth = 0.3, width = 1, height = 1) +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    scale_y_continuous(limits   = row_limits, expand = c(0, 0),
                       breaks   = feature_labels$Row,
                       labels   = feature_labels$Figure_label,
                       position = 'right') +
    scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B',
                         midpoint = 0, 
                         limits   = c(-lim, lim),
                         name     = 'Mean log10 ratio\nrelative to C_R') +
    labs(x = 'Soil history × Amendment', y = NULL) +
    theme_minimal(base_size = base_font_size) +
    theme_common +
    theme(axis.text.x = element_text(angle = 45, hjust = 1,
                                     size = axis_text_size),
          # The right-side labels start at the same left edge.
          axis.text.y.right = element_text(size = 12,
                                           colour = 'black', hjust = 0,
                                           margin = margin(l = 3)),
          axis.ticks.y = element_blank(),
          plot.margin = margin(5.5, 5.5, 5.5, 0),
          legend.key.height = grid::unit(5, 'mm'))

  # ---- Soil-history annotation matching Figure 1B ----------------------------

  # Borderless coloured strip, with full history names centred over each
  # three-amendment block. Using fixed fill values preserves the heatmap's
  # existing continuous colour scale and legend.
  for (soil in levels(m$Soiltype)) {
    b <- b + geom_tile(data = dplyr::filter(soil_strip, Soiltype == soil),
                       aes(x = Group, y = soil_strip_y),
                       inherit.aes = FALSE,
                       width = 1, height = 0.18,
                       fill = unname(soil_colors[soil]), colour = NA)
  }

  b <- b + geom_text(data = soil_history_labels,
                     aes(x = Group, y = soil_label_y, label = Label),
                     inherit.aes = FALSE,
                     size = 5, colour = 'black', fontface = 'plain')

  # ---- Combine Figure 6 ------------------------------------------------------

  # Class names replace the redundant class legend. Keep the ratio legend.
  fig <- (a | b_class | b) +
    plot_layout(widths = c(1, 0.07, 2.0), guides = 'collect') &
    theme(legend.position = 'right',
          legend.title = element_text(size = legend_title_size),
          legend.text  = element_text(size = legend_text_size))

} else {

  fig <- a + labs(subtitle = 'No features significant after BH correction')

}

# ---- Combine all feature-level results and save table ---------------------

# Include all exported features so that excluded near-duplicates remain traceable.
# ANOVA, contrasts and group ratios are NA for features not analysed.
contrast_wide <- contrasts %>%
  pivot_wider(id_cols     = FeatureID, 
              names_from  = c(Soiltype, Contrast),
              values_from = c(Log10_ratio, Geometric_mean_ratio, SE, df, Lower95,
                              Upper95, p, q_BH, Significant),
              names_glue  = '{Soiltype}_{Contrast}_{.value}')
ratio_tbl <- data.frame(FeatureID = selected, ratios, check.names = FALSE)
names(ratio_tbl)[-1] <- paste0('Log10_ratio_vs_CR_', names(ratio_tbl)[-1])

results <- qc %>%
  left_join(stats,         by = 'FeatureID') %>%
  left_join(contrast_wide, by = 'FeatureID') %>%
  left_join(ratio_tbl,     by = 'FeatureID') %>%
  mutate(Heatmap_rank      = match(FeatureID, heat_ids),
         Significance_rank = heat_features$Significance_rank[
           match(FeatureID, heat_features$FeatureID)]) %>%
  arrange(desc(Retain_primary), min_q, FeatureID)

write_tbl(results, 'Figure_6_metabolomics_results.csv')
save_fig(fig, 'Figure_6.png', 16, 10.5)
print(fig)


# ---- Supplementary PCA: experimental and untreated soils ---------------------
# This PCA is supplementary only. The original 18-sample PCA, factorial
# analyses, Figure 6 and all associated statistical outputs remain unchanged.
#
# Untreated C/N/O are single samples (not biological replicates). To ensure
# comparability, use the original retained features that also meet the
# peak-rating and blank criteria in all three untreated reference samples.
# Normalise untreated samples against the same treated-sample PQN reference
# spectrum; do not refit the main statistical models including untreated soils.

untreated_ids <- c('C', 'N', 'O')
untreated_cols <- area_cols[match(untreated_ids, area_ids)]
stopifnot(!anyNA(untreated_cols))

untreated_area <- make_matrix(untreated_cols, untreated_ids)
untreated_ratings <- make_matrix(
  sub('^Area:', 'Peak Rating:', untreated_cols), untreated_ids)

untreated_good <- is.finite(untreated_area) & untreated_area > 0 &
  is.finite(untreated_ratings) & untreated_ratings >= rating_cut &
  sweep(untreated_area, 1, blank_ratio * blank, '>')

untreated_good[is.na(untreated_good)] <- FALSE
common_features <- selected[
  rowSums(untreated_good[selected, , drop = FALSE]) == length(untreated_ids)
]

if (length(common_features) < 2L) {
  stop('Fewer than two retained LC-MS features pass QC in all untreated soils; ',
       'a common-feature supplementary PCA cannot be calculated.')
}

# Use the same reference spectrum and normalisation scale as the main analysis.
# Restricting the PCA to common_features avoids imputing untreated peak areas.
# The strict PQN reference set may contain peaks that do not pass untreated QC,
# so use complete, positive reference signals for the normalisation factors.
untreated_ref_ids <- ref_ids[
  rowSums(is.finite(untreated_area[ref_ids, , drop = FALSE]) &
            untreated_area[ref_ids, , drop = FALSE] > 0) ==
    length(untreated_ids)
]
if (length(untreated_ref_ids) < 10L) {
  stop('Too few valid PQN reference features in the untreated samples.')
}

reference_spectrum <- apply(
  t(pot[untreated_ref_ids, , drop = FALSE]), 2, median)
treated_quotients <- apply(
  sweep(t(pot[untreated_ref_ids, , drop = FALSE]),
        2, reference_spectrum, '/'), 1, median)
untreated_quotients <- apply(
  sweep(t(untreated_area[untreated_ref_ids, , drop = FALSE]),
        2, reference_spectrum, '/'), 1, median)

# Match the normalisation scale of the original treated-only PQN factors.
untreated_pqn <- untreated_quotients / median(treated_quotients)
stopifnot(all(is.finite(untreated_pqn) & untreated_pqn > 0))

untreated_log <- log10(sweep(
  t(untreated_area[common_features, , drop = FALSE]),
  1, untreated_pqn, '/'))

# For the treated samples, preserve their original PQN-normalised values.
combined_log <- rbind(
  logmat[, common_features, drop = FALSE],
  untreated_log[, common_features, drop = FALSE])
stopifnot(all(is.finite(combined_log)), !anyDuplicated(rownames(combined_log)))

# Joint PCA: all 21 samples contribute to the ordination. The axes are therefore
# not directly comparable to those from the treated-only PCA above.
pca_all <- stats::prcomp(combined_log, center = TRUE, scale. = FALSE)
pca_all_ve <- 100 * pca_all$sdev^2 / sum(pca_all$sdev^2)

pca_all_scores <- data.frame(Code = rownames(combined_log),
                             PC1 = pca_all$x[, 1],
                             PC2 = pca_all$x[, 2],
                             stringsAsFactors = FALSE)
pca_all_scores$Soiltype  <- c(as.character(m$Soiltype), untreated_ids)
pca_all_scores$Treatment <- c(as.character(m$Treatment),
                              rep('Untreated', length(untreated_ids)))
pca_all_scores$Sample_type <- ifelse(
  pca_all_scores$Treatment == 'Untreated', 'Untreated', 'Experimental')
pca_all_scores$Soiltype <- factor(
  pca_all_scores$Soiltype, levels = c('C', 'N', 'O'))
pca_all_scores$Treatment <- factor(
  pca_all_scores$Treatment, levels = c('R', 'J', 'V', 'Untreated'))

# Existing soil colours from 00_common.R are reused. Untreated samples use a
# prominent filled diamond; experimental treatments use their own shapes.
p_pca_all <- ggplot(
  pca_all_scores,
  aes(x = PC1, y = PC2, colour = Soiltype, shape = Treatment)) +
  geom_hline(yintercept = 0, linewidth = 0.35,
             linetype = 'dashed', colour = 'grey60') +
  geom_vline(xintercept = 0, linewidth = 0.35,
             linetype = 'dashed', colour = 'grey60') +
  geom_point(size = 3.8, stroke = 1.1) +
  scale_y_continuous(limits = c(-5, 4))+
  geom_text(data = subset(pca_all_scores, Sample_type == 'Untreated'),
            aes(label = paste0('Untreated ', Code)),
            vjust = -1.0, show.legend = FALSE, size = 4.5) +
  scale_colour_manual(values = soil_colors,
                      breaks = c('C', 'N', 'O'),
                      labels = c('Conventional', 'Natural', 'Organic'),
                      name = 'Soil history') +
  scale_shape_manual(values = c(R = 16, J = 17, V = 15, Untreated = 18),
                     breaks = c('R', 'J', 'V', 'Untreated'),
                     labels = c('Mineral fertiliser', 'Jeevamrit',
                                'Vermicompost', 'Untreated'),
                     name = 'Amendment') +
  coord_equal() +
  labs(x = sprintf('PC1 (%.1f%%)', pca_all_ve[1]),
       y = sprintf('PC2 (%.1f%%)', pca_all_ve[2])) +
  theme_fig() +
  theme_common +
  theme(legend.position = 'right')

write_tbl(pca_all_scores, 'Figure_S_metabolomics_PCA_scores.csv')
write_tbl(
  data.frame(PC = paste0('PC', seq_along(pca_all_ve)),
             Variance_explained_percent = pca_all_ve,
             N_features = length(common_features),
             N_experimental_samples = nrow(logmat),
             N_untreated_samples = length(untreated_ids)),
  'Figure_S_metabolomics_PCA_variance.csv')
write_tbl(
  data.frame(FeatureID = common_features),
  'Figure_S_metabolomics_PCA_common_features.csv')
save_fig(p_pca_all, 'Figure_S_metabolomics_PCA_with_untreated.png', 11, 8)
print(p_pca_all)

cat('Supplementary PCA: ', nrow(combined_log), ' samples and ',
    ncol(combined_log), ' common QC-passing LC-MS features.\n', sep = '')
