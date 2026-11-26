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
