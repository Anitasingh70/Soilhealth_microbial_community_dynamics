# -----------------------------------------------------------------------------
# FIGURE 2 | Variance explained across response domains
# -----------------------------------------------------------------------------

source('scripts/00_common.R')

# ---- Settings ----------------------------------------------------------------

# Figure 2 is read alongside the wide, two-panel Figure 1. Matching nominal
# ggplot font sizes produced much smaller-looking lettering in the final PNG.
# Increase Figure 2 text sizes to match their apparent size in Figure 1.
# theme element_text sizes are in pt; geom_text sizes are in mm.
base_font_size   <- 26
axis_title_size  <- 32
axis_text_size   <- 23
legend_text_size <- 23
section_size_mm  <- 27 / 2.845276  # Approximately 27 pt section headings
star_size_mm     <- 6.5            # Slightly enlarged, to fit narrow segments

effects <- c('Soil history', 'Amendment', 'Interaction')
terms <- c('Soiltype', 'Treatment', 'Soiltype:Treatment')

# ---- Read existing factorial results -----------------------------------------

read_results <- function(filename) {
  path <- file.path('tables', filename)
  if (!file.exists(path)) {
    stop('Missing ', path, '. Run the corresponding figure script first.')
  }
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}

# Convert exported adonis2 tables to the same format as fit_factor().
read_permanova <- function(filename, response) {
  x <- read_results(filename)
  stopifnot(all(c('Term', 'Df', 'R2', 'F', 'Pr(>F)') %in% names(x)),
            !anyDuplicated(x$Term))
  i <- match(terms, x$Term)
  j <- match('Residual', x$Term)
  if (anyNA(c(i, j)) || !isTRUE(all(x$Df[i] == c(2, 2, 4))) ||
      !isTRUE(x$Df[j] > 0)) {
    stop(filename, ': expected a 3 x 3 factorial PERMANOVA with residual df. ',
         'Check that Treatment contains R, J and V, then rerun the source script.')
  }
  data.frame(Response = response, Effect = effects,
             eta2 = x$R2[i], p = x[['Pr(>F)']][i],
             F = x$F[i], df = x$Df[i], residual_df = x$Df[j])
}

# ---- Plant biomass and soil properties: Figure 1 -----------------------------

# Import the actual ANOVAs, including log1p(total biomass) and variable-specific
# transformations. Do not refit models using untransformed measurements.
plant_soil <- read_results('Figure_1_two_way_ANOVA_effects.csv')
response_vars <- c('log1p_total', 'log_tillers', env_vars)

stopifnot(all(c('Response', 'Effect', 'eta2', 'p', 'F', 'df', 'residual_df') %in%
                names(plant_soil)),
          all(response_vars %in% plant_soil$Response))

plant_soil <- plant_soil %>%
  filter(Response %in% response_vars) %>%
  mutate(Response = dplyr::recode(Response,
                                    log1p_total = 'Total_biomass',
                                    log_tillers = 'Tillers'))

# Tiller bars and significance stars now both come from the same
# log1p(Tillers) factorial ANOVA exported by Figure 1.

# ---- Bacterial community: Figure 3 -------------------------------------------

# Genus-level relative abundance, Bray-Curtis distance.
bacteria <- read_permanova('Figure_3_PERMANOVA.csv', 'Bacterial composition')

# ---- Observed bacterial genera: Figure 3 supplementary analysis ---------------

# Use the 100-rarefaction mean for each biological sample from Script 03.
# Refit the same untransformed factorial ANOVA used in its supplementary table,
# so ordinary eta-squared and p-values come from the same model.
alpha_samples <- read_results('Figure_S_Bacterial_alpha_diversity_samples.csv')
required_alpha <- c('Code', 'Soiltype', 'Treatment', 'Observed')
stopifnot(all(required_alpha %in% names(alpha_samples)),
          !anyDuplicated(alpha_samples$Code),
          all(is.finite(alpha_samples$Observed)))

alpha_meta <- read_meta()
stopifnot(setequal(alpha_samples$Code, alpha_meta$Code))
alpha_samples <- alpha_samples[match(alpha_meta$Code, alpha_samples$Code), , drop = FALSE]
stopifnot(identical(as.character(alpha_samples$Code), as.character(alpha_meta$Code)),
          identical(as.character(alpha_samples$Soiltype), as.character(alpha_meta$Soiltype)),
          identical(as.character(alpha_samples$Treatment), as.character(alpha_meta$Treatment)))

observed_genera <- fit_factor(alpha_samples$Observed, alpha_meta, 'Observed genera')

# Confirm consistency with the factorial ANOVA exported by Script 03.
alpha_anova <- read_results('Figure_S_Bacterial_alpha_diversity_ANOVA.csv')
stopifnot(all(c('Metric', 'Effect', 'p') %in% names(alpha_anova)))
observed_tests <- alpha_anova[alpha_anova$Metric == 'Observed', , drop = FALSE]
stopifnot(nrow(observed_tests) == length(terms),
          identical(as.character(observed_tests$Effect), terms),
          isTRUE(all.equal(observed_tests$p, observed_genera$p,
                           tolerance = 1e-8, check.attributes = FALSE)))

# ---- Predicted EC composition: Figure 4 ---------------------------------------

# Import the omnibus PERMANOVA on the complete CLR-transformed EC profile.
# The PICRUSt2 script exports this using the same matrix as its univariate tests.
ec <- read_permanova('Figure_4_PERMANOVA.csv', 'Predicted EC profile')

# ---- EcoPlate substrate use: Figure 5 ----------------------------------------

# Hellinger-transformed plate-level AUC profiles, Euclidean distance.
# The EcoPlate export must use Treatment = Amendment (R/J/V), not C_R etc.
plate <- read_permanova('Figure_5_PERMANOVA.csv', 'Substrate-use profile')

# ---- Metabolomic profile: Figure 6 -------------------------------------------

# Euclidean distance on the final log10 PQN-normalised, deduplicated matrix.
# Import the PERMANOVA; do not repeat filtering, normalisation or autoscaling.
met <- read_permanova('Figure_6_PERMANOVA.csv', 'Metabolomic profile')

# ---- Combine and validate effect sizes ---------------------------------------

results <- dplyr::bind_rows(plant_soil, bacteria, observed_genera, ec, plate, met)

# All responses must have exactly one estimate for each factorial effect.
effect_counts <- table(results$Response, factor(results$Effect, levels = effects))
stopifnot(
  all(effect_counts == 1L),
  all(is.finite(results$eta2)),
  all(results$eta2 >= -1e-10 & results$eta2 <= 1 + 1e-10),
  all(is.finite(results$p) & results$p >= 0 & results$p <= 1),
  all(results$residual_df > 0),
  all(tapply(results$eta2, results$Response, sum) <= 1 + 1e-8)
)

category_order <- c('Plant performance',
                    'Soil properties and enzymes',
                    'Microbial composition and function')

results <- results %>%
  mutate(
    Category = case_when(
      Response %in% c('Total_biomass', 'Tillers') ~ category_order[1],
      Response %in% env_vars ~ category_order[2],
      Response %in% c('Bacterial composition', 'Predicted EC profile',
                      'Substrate-use profile', 'Metabolomic profile',
                      'Observed genera') ~ category_order[3],
      TRUE ~ NA_character_),
    Statistic = if_else(Response %in% c('Total_biomass', 'Tillers', 'Observed genera', env_vars),
                        'eta2', 'R2'),
    Category = factor(Category, levels = category_order),
    Effect = factor(Effect, levels = effects),
    Stars = case_when(p < 0.001 ~ '***',
                      p < 0.01  ~ '**',
                      p < 0.05  ~ '*',
                      TRUE ~ ''))
stopifnot(!anyNA(results$Category))

# Export the three original model effects; do not export the derived residual as
# a fourth statistical test.
write_tbl(results, 'Figure_2_all_effect_sizes.csv')

# ---- Arrange responses and calculate stacked segments ------------------------

# Rank by the combined explanatory effect size within each of the three groups.
response_order <- results %>%
  group_by(Category, Response) %>%
  summarise(Total_explained = sum(eta2), .groups = 'drop') %>%
  arrange(Category, desc(Total_explained), Response) %>%
  mutate(y = rev(seq_len(n())) +
      (length(category_order) - as.integer(Category)) * 1.3)

# Optional fourth (grey) segment to show unexplained variation up to 100%.
show_residual <- TRUE

plot_data <- results %>%
  select(Category, Response, Effect, eta2, Stars) %>%
  left_join(response_order %>% select(Response, y), by = 'Response') %>%
  mutate(Effect = as.character(Effect))

if (show_residual) {
  residuals <- response_order %>%
    transmute(Category, Response, y,
              Effect = 'Residual',
              eta2 = pmax(0, 1 - Total_explained),
              Stars = '')
  plot_data <- bind_rows(plot_data, residuals)
}

plot_data <- plot_data %>%
  mutate(
    Effect = factor(Effect, levels = c(effects, 'Residual')),
    Percent = 100 * eta2
  ) %>%
  arrange(Category, Response, Effect) %>%
  group_by(Response) %>%
  mutate(
    xmax = cumsum(Percent),
    xmin = xmax - Percent,
    xmid = (xmin + xmax) / 2,
    # Place SOC amendment stars inside their segment even if it is narrow.
    # Retain the existing above-bar placement for other narrow segments.
    above_bar = Percent < 8 & Stars != '' &
      !(Response == 'SOC' & Effect == 'Amendment'),
    star_y = if_else(above_bar, y + 0.40, y),
    star_colour = if_else(above_bar, 'black',
                          if_else(Effect == 'Amendment', 'black', 'white'))
  ) %>%
  ungroup()

# ---- Publication labels and group headings -----------------------------------

response_labels <- c(Total_biomass           = 'Total biomass',
                     Tillers                 = 'Number of tillers',
                     pH                      = 'pH', 
                     EC                      = 'Electrical conductivity',
                     ORP                     = 'Oxidation-reduction potential',
                     Fe                      = 'Fe', 
                     AP                      = 'Available P',
                     NitrateN                = 'Nitrate N', 
                     AmmoniaN                = 'Ammonia N',
                     TotalN                  = 'Total N', 
                     SOC                     = 'Soil organic C',
                     Dehydrogenase           = 'Dehydrogenase',
                     Phosphatase             = 'Phosphatase', 
                     Urease                  = 'Urease',
                     `Bacterial composition` = 'Bacterial composition',
                     `Observed genera`       = 'Observed genera',
                     `Predicted EC profile`  = 'Predicted enzyme profile',
                     `Substrate-use profile` = 'Substrate-use profile',
                     `Metabolomic profile`   = 'Metabolomic profile')
stopifnot(all(response_order$Response %in% names(response_labels)))

headers <- response_order %>%
  group_by(Category) %>%
  summarise(y = max(y) + 0.90, .groups = 'drop') %>%
  mutate(label = as.character(Category))

# ---- One stacked horizontal bar per response ---------------------------------

# All bars use the same numeric y-axis thickness. Only typography is enlarged.

bar_half_height <- 0.31  # Same 0.62-unit thickness for every response.

p <- ggplot() +
  geom_rect(data = plot_data,
            aes(xmin = xmin, xmax = xmax,
                ymin = y - bar_half_height, ymax = y + bar_half_height,
                fill = Effect),
            colour = 'white', linewidth = 0.35) +
  geom_text(data = plot_data %>% filter(Stars != ''),
            aes(x = xmid, y = star_y, label = Stars, colour = star_colour),
            size = star_size_mm, fontface = 'bold', vjust = 0.58,
            show.legend = FALSE) +
  geom_text(data = headers,
            aes(x = 0, y = y, label = label),
            hjust = 0, fontface = 'bold', size = section_size_mm) +
  scale_fill_manual(values = c('Soil history' = '#0072B2',
                               'Amendment'    = '#E69F00',
                               'Interaction'  = '#7B3294',
                               'Residual'     = '#D9D9D9'),
                    breaks = c(effects, if (show_residual) 'Residual')) +
  scale_colour_identity() +
  scale_y_continuous(breaks = response_order$y,
                     labels = unname(response_labels[response_order$Response]),
                     limits = c(min(response_order$y) - 0.65,
                                max(headers$y) + 0.55),
                     expand = expansion(mult = 0)) +
  scale_x_continuous(breaks = seq(0, 100, 20),
                     limits = c(0, 100.1),
                     expand = expansion(mult = 0)) +
  labs(x = 'Variance explained (%)', y = NULL, fill = NULL) +
  theme_fig(base = base_font_size) +
  theme(panel.border = element_blank(),
        panel.grid.major.x = element_line(colour = 'grey90', linewidth = 0.35),
        panel.grid.major.y = element_blank(),
        axis.text.y  = element_text(size = axis_text_size, colour = 'black'),
        axis.text.x  = element_text(size = axis_text_size, colour = 'black'),
        axis.title.x = element_text(size = axis_title_size),
        legend.position = 'bottom',
        legend.text = element_text(size = legend_text_size),
        plot.margin = margin(12, 55, 5, 0))

save_fig(p, 'Figure_2.png', 12, 12)
print(p)


# -----------------------------------------------------------------------------
# SUPPLEMENTARY ANALYSIS | Do amendments make conventional soils more similar
# to natural or organically managed reference soils?
# -----------------------------------------------------------------------------
# This script is self-contained when run from the project root. It uses the
# SAME analytical transformations and profiles as Figures 1 and 3-6, but does not
# alter their original figures or ANOVA/PERMANOVA results.
#
# Primary comparisons: C_J and C_V versus C_R, measuring distance to N_R
# and O_R, in each domain with observations from the same assay.
# Additional single-reference comparisons:
#   - soil properties: untreated C, N, O from data/untreated_soil.csv
#   - LC-MS: untreated C, N, O from Area: C/N/O.raw in data/metabolomics.csv
# For soil properties, N_R/O_R and untreated C/N/O comparisons use the same
# set of soil variables shared by the experimental and untreated datasets.
#
# A NEGATIVE Delta_distance (amended - C_R) means closer to the reference.
# A POSITIVE Percent_closer means the distance decreased versus C_R.
# Differences are tested by EXACT permutations of the conventional sample
# labels for each 2-group contrast, holding the target reference fixed.
# These tests are conditional on the sampled target reference; they do NOT
# prove restoration, temporal recovery or equivalence to natural/organic soil.
# In particular, untreated C/N/O represent a SINGLE observation each.
# Two-sided exact p-values have coarse resolution: with n=4, 3 or 2 per
# conventional treatment there are 70, 20 or 6 possible permutations.
# -----------------------------------------------------------------------------

source('scripts/00_common.R')

# Keep all temporary objects local, preserving Script 02's existing objects.
local({

# Output settings (all outputs are ADDITIONAL supplementary files).
convergence_bootstrap_reps <- 1999L
convergence_seed           <- 123L
convergence_alpha          <- 0.05

# -----------------------------------------------------------------------------
# 1. Methods: centroid-to-reference dissimilarity and exact randomisation test
# -----------------------------------------------------------------------------

convergence_distance <- function(x, y, metric = 'euclidean') {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)))
  if (identical(metric, 'bray')) {
    # Bray-Curtis on group-average relative genus abundances, as in Figure 3.
    as.numeric(vegan::vegdist(rbind(x, y), method = 'bray'))
  } else if (identical(metric, 'euclidean')) {
    sqrt(sum((x - y)^2))
  } else {
    stop('Unknown metric: ', metric)
  }
}

# Convert sample-level profiles into comparable group-average profiles.
convergence_group_mean <- function(x, idx) {
  if (!length(idx)) stop('Empty sample group')
  colMeans(x[idx, , drop = FALSE])
}

# Exact two-sided test of the difference in centroid-to-reference distance.
# Only the conventional treatment labels are permuted. The N/O target is kept
# fixed, avoiding pseudoreplication from treating pairs of distances as samples.
convergence_exact_test <- function(profile, conventional_idx, amendment_idx,
                                   reference, metric) {
  n_r <- length(conventional_idx)
  n_a <- length(amendment_idx)
  pooled <- c(conventional_idx, amendment_idx)
  stopifnot(n_r >= 2L, n_a >= 2L, !anyDuplicated(pooled))

  delta <- function(ridx, aidx) {
    convergence_distance(convergence_group_mean(profile, aidx), reference, metric) -
      convergence_distance(convergence_group_mean(profile, ridx), reference, metric)
  }
  observed <- delta(conventional_idx, amendment_idx)

  # Exhaustive enumeration is feasible for all domains (4+4, 3+3 or 2+2).
  combinations <- utils::combn(seq_along(pooled), n_r)
  all_positions <- seq_along(pooled)
  null_delta <- apply(combinations, 2L, function(rpos) {
    delta(pooled[rpos], pooled[all_positions[!all_positions %in% rpos]])
  })
  # Exact test includes the observed assignment; no Monte Carlo +1 correction.
  tolerance <- 1e-10 * max(1, abs(observed), max(abs(null_delta)))
  p_two_sided <- mean(abs(null_delta) >= abs(observed) - tolerance)
  list(delta = observed, p = p_two_sided,
       n_permutations = length(null_delta), null_delta = as.numeric(null_delta))
}

# Nonparametric percentile intervals from resampling biological samples within
# each conventional treatment and within the reference (if replicated).
# For SINGLE untreated reference observations the target is held fixed:
# intervals thus do not represent uncertainty about the reference population.
convergence_bootstrap <- function(profile, ridx, aidx, reference_rows,
                                  reference_fixed, metric, B) {
  stopifnot(B >= 99L)
  replicate(B, {
    ri <- sample(ridx, length(ridx), replace = TRUE)
    ai <- sample(aidx, length(aidx), replace = TRUE)
    target <- if (!is.null(reference_fixed)) reference_fixed else {
      ii <- sample(reference_rows, length(reference_rows), replace = TRUE)
      convergence_group_mean(profile, ii)
    }
    convergence_distance(convergence_group_mean(profile, ai), target, metric) -
      convergence_distance(convergence_group_mean(profile, ri), target, metric)
  })
}

# Register matrices and their metadata. One row = one biological sample.
# Untreated reference vectors (if supplied) have the SAME columns and scale.
convergence_domains <- list()
convergence_add_domain <- function(name, profile, metadata, metric,
                                   untreated = NULL,
                                   untreated_feature_mask = NULL,
                                   transformation = '', notes = '') {
  profile <- as.matrix(profile)
  storage.mode(profile) <- 'double'
  stopifnot(is.matrix(profile), nrow(profile) == nrow(metadata),
            ncol(profile) >= 1L, all(is.finite(profile)),
            !anyDuplicated(rownames(profile)),
            !is.null(rownames(profile)),
            !anyNA(metadata$Soiltype), !anyNA(metadata$Treatment),
            all(c('C_R', 'C_J', 'C_V', 'N_R', 'O_R') %in%
                  paste(metadata$Soiltype, metadata$Treatment, sep = '_')))
  if (!is.null(untreated)) {
    untreated <- as.matrix(untreated)
    storage.mode(untreated) <- 'double'
    stopifnot(identical(colnames(untreated), colnames(profile)),
              all(c('C', 'N', 'O') %in% rownames(untreated)),
              all(is.finite(untreated)))
    if (!is.null(untreated_feature_mask)) {
      stopifnot(is.logical(untreated_feature_mask),
                length(untreated_feature_mask) == ncol(profile),
                !anyNA(untreated_feature_mask),
                sum(untreated_feature_mask) >= 2L)
    }
  }
  convergence_domains[[name]] <<- list(
    data = profile,
    soil = as.character(metadata$Soiltype),
    amendment = as.character(metadata$Treatment),
    metric = metric, baseline = untreated,
    baseline_feature_mask = untreated_feature_mask,
    transformation = transformation, notes = notes)
}

# -----------------------------------------------------------------------------
# 2. Soil properties: Figure 1's variable-specific transformations
# -----------------------------------------------------------------------------
meta <- read_meta()
untreated_soil_path <- 'data/untreated_soil.csv'
if (!file.exists(untreated_soil_path)) {
  stop('Missing ', untreated_soil_path,
       '. Place the supplied untreated_soil.csv in your project data/ folder.')
}
soil_untreated <- read.csv(untreated_soil_path, check.names = FALSE)
stopifnot('Soiltype' %in% names(soil_untreated),
          !anyDuplicated(soil_untreated$Soiltype),
          all(soil_levels %in% soil_untreated$Soiltype))

# Soil assay is restricted to the variables present in BOTH tables; notably,
# untreated soil contains no NitrateN or AmmoniaN.
soil_variables <- env_vars[env_vars %in% names(soil_untreated)]
stopifnot(length(soil_variables) >= 2L,
          all(vapply(meta[soil_variables], is.numeric, logical(1))),
          all(vapply(soil_untreated[soil_variables], is.numeric, logical(1))))
soil_untreated <- soil_untreated[match(soil_levels, soil_untreated$Soiltype), ]

# Identical response transforms to 01_figure1_plant_and_soil.R.
soil_log1p_variables <- c('ORP', 'EC', 'AP', 'TotalN', 'SOC',
                          'Dehydrogenase', 'Phosphatase')
soil_transform <- function(x, variable) {
  if (variable %in% soil_log1p_variables) {
    if (any(x < 0 | !is.finite(x))) stop('Invalid log1p soil input: ', variable)
    log1p(x)
  } else {
    x
  }
}
soil_treated <- vapply(soil_variables, function(v) soil_transform(meta[[v]], v),
                       numeric(nrow(meta)))
soil_baseline <- vapply(soil_variables,
                        function(v) soil_transform(soil_untreated[[v]], v),
                        numeric(nrow(soil_untreated)))
rownames(soil_treated) <- as.character(meta$Code)
rownames(soil_baseline) <- soil_untreated$Soiltype
stopifnot(all(is.finite(soil_treated)), all(is.finite(soil_baseline)))

# Standardisation is fitted to the 36 treated observations ONLY and then
# applied unchanged to all three untreated reference values.
soil_mean <- colMeans(soil_treated)
soil_sd <- apply(soil_treated, 2, stats::sd)
stopifnot(all(is.finite(soil_sd) & soil_sd > 0))
soil_treated_z <- sweep(sweep(soil_treated, 2, soil_mean, '-'), 2, soil_sd, '/')
soil_baseline_z <- sweep(sweep(soil_baseline, 2, soil_mean, '-'), 2, soil_sd, '/')

convergence_add_domain('Soil properties and enzymes', soil_treated_z, meta,
  metric = 'euclidean', untreated = soil_baseline_z,
  transformation = 'Figure 1 variable-specific transforms; z-scored on treated samples',
  notes = paste('Untreated references n=1; shared variables:',
                paste(soil_variables, collapse = ', ')))

write_tbl(data.frame(Variable = soil_variables,
                     Transform = ifelse(soil_variables %in% soil_log1p_variables,
                                        'log1p', 'Original'),
                     Treated_mean_transformed = unname(soil_mean),
                     Treated_SD_transformed = unname(soil_sd)),
          'Convergence_soil_scaling_parameters.csv')

# -----------------------------------------------------------------------------
# 3. Wheat response variables (optional, not evidence of restored soil state)
# -----------------------------------------------------------------------------
meta$Total_biomass <- meta$Shoot_dry_weight + meta$Root_dry_weight
plant_profile <- cbind(Total_biomass = log1p(meta$Total_biomass),
                       Tillers = log1p(meta$Tillers))
plant_sd <- apply(plant_profile, 2L, stats::sd)
stopifnot(all(plant_sd > 0))
plant_profile <- scale(plant_profile, center = TRUE, scale = TRUE)
rownames(plant_profile) <- as.character(meta$Code)
convergence_add_domain('Plant performance', plant_profile, meta, 'euclidean',
  transformation = 'log1p(total biomass, tillers), then treated-sample z scores',
  notes = 'Similarity in plant responses is not evidence of soil rehabilitation')

# -----------------------------------------------------------------------------
# 4. Bacterial composition: genus-level Bray-Curtis from Figure 3
# -----------------------------------------------------------------------------
b <- read_bacteria(meta)
genera <- as.character(b$tax$Genus)
genera[is.na(genera) | !nzchar(genera)] <- 'Unclassified'
genus_counts <- rowsum(b$counts, genera)
genus_rel <- t(genus_counts)
genus_rel <- sweep(genus_rel, 1, rowSums(genus_rel), '/')
stopifnot(identical(rownames(genus_rel), as.character(b$meta$Code)))
convergence_add_domain('Bacterial composition', genus_rel, b$meta, 'bray',
  transformation = 'Genus relative abundance; Bray-Curtis on mean profiles',
  notes = 'Same genus aggregation and metric as Figure 3')

# -----------------------------------------------------------------------------
# 5. Bacterial richness from repeated rarefactions (Figure 3 supplementary)
# -----------------------------------------------------------------------------
richness_path <- 'tables/Figure_S_Bacterial_alpha_diversity_samples.csv'
if (file.exists(richness_path)) {
  richness <- read.csv(richness_path, check.names = FALSE)
  stopifnot(all(c('Code', 'Observed') %in% names(richness)),
            !anyDuplicated(richness$Code),
            setequal(richness$Code, meta$Code))
  richness <- richness[match(meta$Code, richness$Code), , drop = FALSE]
  richness_z <- matrix(as.numeric(scale(richness$Observed)), ncol = 1L,
                       dimnames = list(as.character(meta$Code), 'Observed_genera'))
  convergence_add_domain('Observed bacterial genera', richness_z, meta, 'euclidean',
    transformation = 'Sample-level mean observed genera across 100 rarefactions; z-score',
    notes = 'One-dimensional descriptive comparison')
} else {
  message('Observed genera comparison skipped: missing ', richness_path,
          '; run Script 03 first to include this response.')
}

# -----------------------------------------------------------------------------
# 6. Predicted enzyme profile: CLR across ALL ECs from Figure 4
# -----------------------------------------------------------------------------
e <- read_ec(meta)
ec_rel <- as.matrix(e$relative)
min_positive <- min(ec_rel[ec_rel > 0])
ec_log <- log(ec_rel + min_positive / 2)
ec_clr <- sweep(ec_log, 2, colMeans(ec_log), '-')
ec_profile <- t(ec_clr)
stopifnot(identical(rownames(ec_profile), as.character(e$meta$Code)))
convergence_add_domain('Predicted enzyme profile', ec_profile, e$meta, 'euclidean',
  transformation = 'CLR of all PICRUSt2-predicted EC relative abundances',
  notes = 'Same full-EC CLR profile as Figure 4 omnibus PERMANOVA')

# -----------------------------------------------------------------------------
# 7. Substrate utilisation: plate-level EcoPlate Hellinger AUC (Figure 5)
# -----------------------------------------------------------------------------
ecop <- ecoplate_auc()
stopifnot(identical(rownames(ecop$matrix),
                    as.character(ecop$metadata$Plate_ID)),
          all(rowSums(ecop$matrix) > 0))
ecop_profile <- sqrt(sweep(ecop$matrix, 1, rowSums(ecop$matrix), '/'))
ecop_meta <- data.frame(Soiltype = ecop$metadata$Soiltype,
                        Treatment = ecop$metadata$Amendment)
convergence_add_domain('EcoPlate substrate utilisation', ecop_profile,
  ecop_meta, 'euclidean',
  transformation = 'Hellinger-transformed individual-substrate AUC',
  notes = 'Plate is the biological unit; same metric as Figure 5 PERMANOVA')

# -----------------------------------------------------------------------------
# 8. LC-MS: replicate Figure 6 QC, deduplication, PQN and log10 processing
# -----------------------------------------------------------------------------
# The primary features and treated PQN factors are defined using ONLY the 18
# experimental samples, exactly as in Script 06. Untreated C/N/O do not alter
# feature selection, treated normalisation or the original Figure 6 analysis.
# Untreated samples are then projected onto the SAME selected feature space
# using a median-quotient factor against the FIXED treated reference spectrum.

raw <- read.csv('data/metabolomics.csv', check.names = FALSE,
                fileEncoding = 'CP1252', stringsAsFactors = FALSE)
raw$FeatureID <- sprintf('LCMS_%04d', seq_len(nrow(raw)))
area_cols <- grep('^Area: .*\\.raw \\(F[0-9]+\\)$', names(raw), value = TRUE)
area_ids <- sub('^Area: (.*)\\.raw \\(F[0-9]+\\)$', '\\1', area_cols)
sample_ids <- area_ids[grepl('^T[1-9]R[12]$', area_ids)]
blank_id <- area_ids[toupper(area_ids) %in% c('BLANK', 'W')]
stopifnot(length(sample_ids) == 18L, length(blank_id) == 1L,
          !anyDuplicated(area_ids), all(c('C', 'N', 'O') %in% area_ids))

number <- function(x) as.numeric(gsub(',', '', trimws(as.character(x)), fixed = TRUE))
make_matrix <- function(cols, ids) {
  stopifnot(all(cols %in% names(raw)))
  x <- vapply(raw[cols], number, numeric(nrow(raw)))
  dimnames(x) <- list(raw$FeatureID, ids)
  x
}
sample_cols <- area_cols[match(sample_ids, area_ids)]
pot <- make_matrix(sample_cols, sample_ids)
ratings <- make_matrix(sub('^Area:', 'Peak Rating:', sample_cols), sample_ids)
blank <- number(raw[[area_cols[match(blank_id, area_ids)]]])
lcms_meta <- meta[match(sample_ids, as.character(meta$Code)), , drop = FALSE]
stopifnot(identical(as.character(lcms_meta$Code), sample_ids),
          all(table(lcms_meta$Soiltype, lcms_meta$Treatment) == 2L),
          all(is.finite(pot)), all(pot > 0),
          all(is.finite(blank) & blank >= 0))

# Identical primary-QC defaults to the supplied 05 script.
min_mz <- 80; max_mz <- 1000; min_rt <- 1; max_rt <- 25
rating_cut <- 4; blank_ratio <- 5; min_rated <- 12L
duplicate_ppm <- 5; duplicate_rt <- 0.05; duplicate_r <- 0.95

qc <- data.frame(FeatureID = raw$FeatureID,
                 mz = number(raw[['m/z']]),
                 RT_min = number(raw[['RT [min]']]),
                 Blank_area = blank)
valid_area <- is.finite(pot) & pot > 0
valid_blank <- is.finite(blank) & blank >= 0
rating_ok <- is.finite(ratings) & ratings >= rating_cut
blank_ok <- sweep(pot, 1, blank_ratio * blank, '>')
blank_ok[is.na(blank_ok)] <- FALSE
blank_ok <- blank_ok & valid_area & valid_blank
good <- rating_ok & blank_ok
cells <- split(seq_len(ncol(pot)), lcms_meta$Group)
paired <- vapply(cells, function(j) rowSums(good[, j, drop = FALSE]) == 2L,
                 logical(nrow(pot)))
qc$N_rating_pass <- rowSums(rating_ok)
qc$N_quality_and_blank <- rowSums(good)
qc$N_paired_cells <- rowSums(paired)
qc$Pass_QC <- is.finite(qc$mz) & qc$mz >= min_mz & qc$mz <= max_mz &
  is.finite(qc$RT_min) & qc$RT_min >= min_rt & qc$RT_min <= max_rt &
  rowSums(valid_area) == ncol(pot) & valid_blank &
  apply(pot, 1, function(x) all(is.finite(x) & x > 0) && sd(log10(x)) > 0) &
  qc$N_paired_cells >= 1L & qc$N_rating_pass >= min_rated
qc$PQN_reference_initial <- qc$Pass_QC &
  qc$N_quality_and_blank == ncol(pot)

candidate_ids <- qc$FeatureID[qc$Pass_QC]
ref_ids_initial <- qc$FeatureID[qc$PQN_reference_initial]
stopifnot(length(candidate_ids) >= 2L, length(ref_ids_initial) >= 10L)

calculate_pqn <- function(ids) {
  stopifnot(length(ids) >= 10L)
  x <- t(pot[ids, , drop = FALSE])
  ref <- apply(x, 2, median)
  factors <- apply(sweep(x, 2, ref, '/'), 1, median)
  factors / median(factors)
}
pqn_initial <- calculate_pqn(ref_ids_initial)
log_initial <- log10(sweep(t(pot[candidate_ids, , drop = FALSE]),
                             1, pqn_initial, '/'))
qc$Median_peak_rating <- apply(ratings, 1, function(x) {
  x <- x[is.finite(x)]
  if (length(x)) median(x) else NA_real_
})
qc$Median_sample_blank_ratio <- NA_real_
qc$Median_sample_blank_ratio[qc$Pass_QC] <- vapply(which(qc$Pass_QC),
  function(i) median(pot[i, ] / blank[i]), numeric(1))

candidates <- qc[qc$Pass_QC, , drop = FALSE]
rank_order <- with(candidates,
  order(-N_rating_pass, -N_quality_and_blank, -Median_peak_rating,
        -Median_sample_blank_ratio, FeatureID, na.last = TRUE))
mass_diff <- 1e6 * abs(outer(candidates$mz, candidates$mz, '-')) /
  (outer(candidates$mz, candidates$mz, '+') / 2)
rt_diff <- abs(outer(candidates$RT_min, candidates$RT_min, '-'))
r <- suppressWarnings(cor(log_initial, method = 'pearson'))
near_duplicate <- mass_diff <= duplicate_ppm & rt_diff <= duplicate_rt &
  is.finite(r) & r >= duplicate_r
diag(near_duplicate) <- FALSE
representative <- rep(NA_character_, length(candidate_ids))
for (i in rank_order) {
  if (!is.na(representative[i])) next
  representative[i] <- candidate_ids[i]
  representative[near_duplicate[i, ] & is.na(representative)] <- candidate_ids[i]
}
keep <- representative == candidate_ids
ref_ids <- qc$FeatureID[qc$PQN_reference_initial &
                         !(qc$FeatureID %in% candidate_ids[!keep])]
pqn <- calculate_pqn(ref_ids)
selected <- candidate_ids[keep]
lcms_profile <- log10(sweep(t(pot[selected, , drop = FALSE]), 1, pqn, '/'))
post_sd <- apply(lcms_profile, 2, sd)
selected <- names(post_sd)[is.finite(post_sd) & post_sd > 0]
lcms_profile <- lcms_profile[, selected, drop = FALSE]
stopifnot(identical(rownames(lcms_profile), as.character(lcms_meta$Code)),
          all(is.finite(lcms_profile)))
cat('Convergence LC-MS: ', length(selected),
    ' retained features after Figure 6-equivalent processing.\n', sep = '')

# Retrieve the 3 original untreated soil LC-MS channels (single samples).
untreated_area_cols <- area_cols[match(soil_levels, area_ids)]
stopifnot(!anyNA(untreated_area_cols))
untreated_raw <- make_matrix(untreated_area_cols, soil_levels)
if (any(!is.finite(untreated_raw[selected, , drop = FALSE])) ||
    any(untreated_raw[selected, , drop = FALSE] <= 0) ||
    any(!is.finite(untreated_raw[ref_ids, , drop = FALSE])) ||
    any(untreated_raw[ref_ids, , drop = FALSE] <= 0)) {
  stop('Untreated LC-MS channels contain missing/nonpositive selected signals. ',
       'Do not impute: specify and document a common complete feature set.')
}

# The unchanged treated-sample median reference defines the PQN denominator.
treated_reference_spectrum <- apply(t(pot[ref_ids, , drop = FALSE]), 2, median)
treated_raw_quotients <- apply(
  sweep(t(pot[ref_ids, , drop = FALSE]), 2, treated_reference_spectrum, '/'),
  1, median)
untreated_raw_quotients <- apply(
  sweep(t(untreated_raw[ref_ids, , drop = FALSE]), 2,
        treated_reference_spectrum, '/'), 1, median)
untreated_pqn <- untreated_raw_quotients / median(treated_raw_quotients)
lcms_untreated <- log10(sweep(t(untreated_raw[selected, , drop = FALSE]),
                               1, untreated_pqn, '/'))
stopifnot(all(is.finite(lcms_untreated)),
          identical(colnames(lcms_profile), colnames(lcms_untreated)),
          identical(rownames(lcms_untreated), soil_levels))

# Extra QC of unreplicated baseline samples. The untreated comparisons use
# ONLY primary features that also pass rating and 5x-blank criteria in ALL
# THREE untreated references. Contemporary treated-to-treated tests retain
# ALL original Figure 6 features. The LC-MS data are never imputed.
untreated_rating <- make_matrix(
  sub('^Area:', 'Peak Rating:', untreated_area_cols), soil_levels)
baseline_pass_blank <- sweep(untreated_raw[selected, , drop = FALSE], 1,
                              blank[match(selected, raw$FeatureID)] * blank_ratio, '>')
baseline_pass_rating <- untreated_rating[selected, , drop = FALSE] >= rating_cut
baseline_pass_rating[is.na(baseline_pass_rating)] <- FALSE
baseline_common_pass <- rowSums(baseline_pass_blank & baseline_pass_rating) == 3L
stopifnot(sum(baseline_common_pass) >= 2L)
write_tbl(data.frame(FeatureID = selected,
                     Pass_all_untreated = as.logical(baseline_common_pass),
                     C_pass = as.logical((baseline_pass_blank & baseline_pass_rating)[, 'C']),
                     N_pass = as.logical((baseline_pass_blank & baseline_pass_rating)[, 'N']),
                     O_pass = as.logical((baseline_pass_blank & baseline_pass_rating)[, 'O'])),
          'Convergence_LCMS_untreated_feature_QC.csv')

lcms_baseline_qc <- data.frame(
  Soiltype = soil_levels,
  n_untreated_samples = 1L,
  Number_primary_features = length(selected),
  N_rating_at_least_4 = colSums(untreated_rating[selected, , drop = FALSE] >= 4,
                              na.rm = TRUE),
  N_above_5_times_blank = colSums(baseline_pass_blank, na.rm = TRUE),
  N_common_QC_passing_features = sum(baseline_common_pass),
  PQN_factor = as.numeric(untreated_pqn),
  All_selected_features_positive = TRUE)
write_tbl(lcms_baseline_qc, 'Convergence_LCMS_untreated_reference_QC.csv')

convergence_add_domain('LC-MS metabolomic profile', lcms_profile, lcms_meta,
  'euclidean', untreated = lcms_untreated,
  untreated_feature_mask = as.logical(baseline_common_pass),
  transformation = 'Figure 6-equivalent log10 PQN-normalised peak areas',
  notes = paste('Single untreated C/N/O channels. Primary treated features:',
                length(selected), '; baseline-QC comparable features:',
                sum(baseline_common_pass)))

# -----------------------------------------------------------------------------
# 9. Test the PRE-SPECIFIED comparisons in every domain
# -----------------------------------------------------------------------------
set.seed(convergence_seed)
results <- list()
permutation_tables <- list()
row_i <- 0L

for (domain_name in names(convergence_domains)) {
  z <- convergence_domains[[domain_name]]
  x <- z$data
  key <- paste(z$soil, z$amendment, sep = '_')
  idx_cr <- which(key == 'C_R')
  stopifnot(length(idx_cr) >= 2L)

  # Treated N_R/O_R: replicated contemporary experimental comparators.
  targets <- list(
    list(label = 'N_R', source = 'Treated reference', history = 'Natural',
         indices = which(key == 'N_R'), fixed = NULL),
    list(label = 'O_R', source = 'Treated reference', history = 'Organic',
         indices = which(key == 'O_R'), fixed = NULL))
  # Untreated chemistry and metabolomics: one sample per legacy category.
  if (!is.null(z$baseline)) {
    for (soil_code in soil_levels) {
      targets[[length(targets) + 1L]] <- list(
        label = paste0('Untreated_', soil_code),
        source = 'Untreated single-sample reference',
        history = unname(soil_names[soil_code]),
        indices = NULL,
        fixed = as.numeric(z$baseline[soil_code, ]))
    }
  }

  # Retain BOTH the contemporaneous N_R/O_R reference profiles and the
  # untreated C/N/O reference measurements for soil properties and enzymes.
  # The former are mineral-fertilised experimental soils, not untreated baselines.
  # All soil-property comparisons use the same variables shared with the
  # untreated dataset (NitrateN and AmmoniaN are excluded for comparability).

  for (target in targets) {
    # Untreated LC-MS references are compared on a separate, explicitly QC-
    # filtered feature subset shared across untreated C/N/O. This prevents
    # weak unreplicated baseline peaks dominating the distance comparisons.
    feature_idx <- if (!is.null(target$fixed) &&
                        !is.null(z$baseline_feature_mask)) {
      which(z$baseline_feature_mask)
    } else {
      seq_len(ncol(x))
    }
    xx <- x[, feature_idx, drop = FALSE]
    reference <- if (is.null(target$fixed)) {
      convergence_group_mean(xx, target$indices)
    } else target$fixed[feature_idx]
    d_cr <- convergence_distance(convergence_group_mean(xx, idx_cr),
                                 reference, z$metric)
    stopifnot(is.finite(d_cr), d_cr > 0)

    for (amend in c('J', 'V')) {
      idx_am <- which(key == paste0('C_', amend))
      d_am <- convergence_distance(convergence_group_mean(xx, idx_am),
                                   reference, z$metric)
      exact <- convergence_exact_test(xx, idx_cr, idx_am,
                                      reference, z$metric)
      boot <- convergence_bootstrap(xx, idx_cr, idx_am,
        reference_rows = target$indices,
        reference_fixed = if (is.null(target$fixed)) NULL else reference,
        metric = z$metric,
        B = convergence_bootstrap_reps)
      ci <- as.numeric(stats::quantile(boot, c(0.025, 0.975), na.rm = TRUE))
      row_i <- row_i + 1L
      results[[row_i]] <- data.frame(
        Domain = domain_name,
        Amendment = if (amend == 'J') 'Jeevamrit' else 'Vermicompost',
        Conventional_group = paste0('C_', amend),
        Reference = target$label,
        Reference_history = target$history,
        Reference_source = target$source,
        Metric = z$metric,
        N_features = ncol(xx),
        N_C_R = length(idx_cr),
        N_C_amendment = length(idx_am),
        N_reference = if (is.null(target$fixed)) length(target$indices) else 1L,
        Distance_C_R = d_cr,
        Distance_C_amendment = d_am,
        Delta_distance = d_am - d_cr,
        Percent_closer = 100 * (d_cr - d_am) / d_cr,
        Direction = if (d_am < d_cr) 'Closer' else if (d_am > d_cr) 'Farther' else 'Unchanged',
        Bootstrap_lower95_delta = ci[1],
        Bootstrap_upper95_delta = ci[2],
        p_exact_two_sided = exact$p,
        Permutations_exhaustive = exact$n_permutations,
        Reference_unreplicated = !is.null(target$fixed),
        Transformation = z$transformation,
        Notes = z$notes,
        stringsAsFactors = FALSE)
      permutation_tables[[row_i]] <- data.frame(
        Domain = domain_name,
        Conventional_group = paste0('C_', amend),
        Reference = target$label,
        Permutation_id = seq_along(exact$null_delta),
        Null_Delta_distance = exact$null_delta)
    }
  }
}

convergence_results <- dplyr::bind_rows(results)
convergence_results <- convergence_results %>%
  dplyr::group_by(Domain) %>%
  dplyr::mutate(p_BH_within_domain = p.adjust(p_exact_two_sided, 'BH')) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(p_BH_all = p.adjust(p_exact_two_sided, 'BH'),
                Significance_BH_all = p_BH_all < convergence_alpha,
                # With n=2 or n=3 per C arm, exact two-sided tests cannot
                # attain p < .05, regardless of the observed contrast.
                Test_can_reach_0_05 = 2 / Permutations_exhaustive < 0.05) %>%
  dplyr::arrange(Domain, Reference_source, Reference, Amendment)

write_tbl(convergence_results, 'Convergence_all_domains_exact_tests.csv')
write_tbl(dplyr::bind_rows(permutation_tables),
          'Convergence_exact_permutation_null_distributions.csv')

# Narrow results table for interpretation in the paper / supplementary text.
convergence_summary <- convergence_results %>%
  dplyr::select(Domain, Reference, Reference_history, Reference_source,
                Conventional_group, Distance_C_R, Distance_C_amendment,
                Delta_distance, Percent_closer, Direction,
                p_exact_two_sided, p_BH_all, N_features,
                N_C_R, N_C_amendment, N_reference,
                Reference_unreplicated, Test_can_reach_0_05)
write_tbl(convergence_summary, 'Convergence_summary_for_manuscript.csv')

cat('\nConvergence results (positive % means closer than C_R):\n')
print(convergence_results %>%
        dplyr::select(Domain, Conventional_group, Reference, Percent_closer,
                      p_exact_two_sided, p_BH_all,
                      N_C_R, N_C_amendment, Reference_unreplicated),
      row.names = FALSE)

# -----------------------------------------------------------------------------
# 10. Supplementary diverging dot plot with 95% confidence intervals
# -----------------------------------------------------------------------------
# Two vertically arranged rows prevent empty panels for measurements that were
# not available from the untreated samples:
#   TOP:    N_R and O_R, with all seven response domains.
#   BOTTOM: untreated C, N and O, with soil properties/enzymes and LC-MS only.
# Both rows show C_J and C_V relative to the C_R distance to each reference.
# Negative percent change = closer to reference; positive = further away.
# The CIs below are the bootstrap intervals for Delta_distance divided by the
# OBSERVED C_R-to-reference distance. The denominator is therefore treated as
# fixed for presentation, as in the existing convergence tables.

convergence_domain_order <- c(
  'Plant performance',
  'Soil properties and enzymes',
  'Observed bacterial genera',
  'Bacterial composition',
  'Predicted enzyme profile',
  'EcoPlate substrate utilisation',
  'LC-MS metabolomic profile'
)

convergence_untreated_domains <- c(
  'Soil properties and enzymes',
  'LC-MS metabolomic profile'
)

convergence_reference_labels <- c(
  N_R = 'Natural (R)',
  O_R = 'Organic (R)',
  Untreated_C = 'Untreated C†',
  Untreated_N = 'Untreated N†',
  Untreated_O = 'Untreated O†'
)

convergence_plot_data <- convergence_results %>%
  dplyr::mutate(
    # The original results table uses the opposite sign (Percent_closer).
    Percent_change = 100 * Delta_distance / Distance_C_R,
    CI_lower = 100 * Bootstrap_lower95_delta / Distance_C_R,
    CI_upper = 100 * Bootstrap_upper95_delta / Distance_C_R,
    Amendment = factor(Amendment, levels = c('Jeevamrit', 'Vermicompost'))
  )

stopifnot(all(is.finite(convergence_plot_data$Percent_change)),
          all(is.finite(convergence_plot_data$CI_lower)),
          all(is.finite(convergence_plot_data$CI_upper)),
          all(convergence_plot_data$CI_lower <=
              convergence_plot_data$CI_upper))

# Use the same colour palette and point separation in both rows. Numbering each
# response explicitly avoids unused y-axis categories in the untreated panels.
make_convergence_row <- function(data, references, domain_order,
                                 heading, show_legend = TRUE,
                                 show_x_title = TRUE) {
  plot_df <- data %>%
    dplyr::filter(Reference %in% references,
                  Domain %in% domain_order) %>%
    dplyr::mutate(
      Reference_label = factor(
        unname(convergence_reference_labels[Reference]),
        levels = unname(convergence_reference_labels[references])),
      Domain = factor(Domain, levels = rev(domain_order)),
      Domain_y = as.numeric(Domain) +
        dplyr::if_else(Amendment == 'Jeevamrit', 0.17, -0.17)
    )

  if (nrow(plot_df) != length(references) * length(domain_order) * 2L) {
    stop('Incomplete convergence data for ', heading,
         ': expected two amendment results for each domain and reference.')
  }

  ggplot(plot_df, aes(colour = Amendment)) +
    geom_vline(xintercept = 0, colour = 'grey40', linewidth = 0.6) +
    geom_segment(aes(x = CI_lower, xend = CI_upper,
                     y = Domain_y, yend = Domain_y), linewidth = 0.7) +
    geom_point(aes(x = Percent_change, y = Domain_y), size = 3.2) +
    facet_wrap(~ Reference_label, ncol = length(references), scales = 'free_x') +
    scale_colour_manual(values = c(Jeevamrit = '#158B83',
                                   Vermicompost = '#BB6A33'), drop = FALSE) +
    scale_y_continuous(
      breaks = seq_along(domain_order),
      labels = rev(domain_order),
      limits = c(0.5, length(domain_order) + 0.5),
      expand = expansion(mult = c(0, 0))) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 5),
                       expand = expansion(mult = c(0.08, 0.08))) +
    labs(x = if (show_x_title) {
           'Change in distance from C_R to reference (%)'
         } else NULL,
         y = NULL, colour = NULL, title = heading) +
    theme_minimal(base_size = 13) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(colour = 'black'),
      axis.text.y = element_text(colour = 'black'),
      strip.text = element_text(face = 'bold'),
      legend.position = if (show_legend) 'top' else 'none',
      plot.title = element_text(size = 14, face = 'bold'),
      plot.margin = margin(7, 10, 5, 7)
    )
}

# N_R and O_R retain all seven manuscript response domains.
plot_treated <- make_convergence_row(
  convergence_plot_data,
  references = c('N_R', 'O_R'),
  domain_order = convergence_domain_order,
  heading = 'Mineral-fertilised reference soils',
  show_legend = TRUE,
  show_x_title = FALSE
)

# Untreated C/N/O appear SIDE BY SIDE in a single row. Only the two domains
# for which untreated measurements exist are displayed.
plot_untreated <- make_convergence_row(
  convergence_plot_data,
  references = c('Untreated_C', 'Untreated_N', 'Untreated_O'),
  domain_order = convergence_untreated_domains,
  heading = 'Untreated reference soils',
  show_legend = FALSE,
  show_x_title = TRUE
)

plot <- (plot_treated / plot_untreated) +
  patchwork::plot_layout(heights = c(2.6, 1.1)) +
  patchwork::plot_annotation(
    title = 'Convergence of amended conventional soils towards reference profiles',
    subtitle = 'Negative = closer to reference; positive = further from reference',
    caption = paste(
      'Points show percentage change in centroid-to-reference distance relative to C_R.',
      '\nHorizontal bars are bootstrap 95% CIs for the distance difference,',
      'scaled by the observed C_R-to-reference distance.',
      '\n† Untreated reference: one observation per soil history; exploratory.'
    )
  )

save_fig(plot, 'Figure_S_convergence_diverging_dotplot.png', 10, 6)
print(plot)

cat('\nIMPORTANT: A smaller endpoint distance does not demonstrate biological',
    ' restoration or a temporal trajectory. The untreated C/N/O references',
    ' are unreplicated. Exact two-sided p-values have minimum attainable',
    ' values of 2/70, 2/20 and 2/6 for n=4, n=3 and n=2, respectively.\n')

}) # End isolated convergence analysis
