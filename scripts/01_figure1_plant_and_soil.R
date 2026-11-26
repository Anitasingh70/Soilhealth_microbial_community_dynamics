# -----------------------------------------------------------------------------
# FIGURE 1 | Wheat biomass and soil properties
# -----------------------------------------------------------------------------

source('scripts/00_common.R')

# ---- 1. Read data and define transformations ---------------------------------

m <- read_meta()
m$Total_biomass <- m$Shoot_dry_weight + m$Root_dry_weight

# All transformations are specified here, before any statistical analyses.
# Original measurements are preserved; all transformed variables use log1p.
log1p_vars <- c('Root_dry_weight', 'Total_biomass', 'Tillers', 'ORP', 'EC', 'AP',
                'NitrateN', 'AmmoniaN', 'TotalN', 'SOC',
                'Dehydrogenase', 'Phosphatase')
original_vars <- c('Shoot_dry_weight', 'pH', 'Fe', 'Urease')

plant_vars <- c('Shoot_dry_weight', 'Root_dry_weight',
                'Total_biomass', 'Tillers')
stopifnot(setequal(c(log1p_vars, original_vars),
                   c(plant_vars, env_vars)),
          all(vapply(m[log1p_vars], function(x) all(is.finite(x) & x >= 0),
                     logical(1))),
          all(is.finite(m$Shoot_dry_weight)),
          all(is.finite(m$Tillers) & m$Tillers == floor(m$Tillers)))

for (v in log1p_vars) m[[paste0('log1p_', v)]] <- log1p(m[[v]])

# Analysis column used for each original variable. Names of the exported
# plant responses preserve compatibility with Figure 3.
response_col <- setNames(c('Shoot_dry_weight', 'log1p_Root_dry_weight',
                           'log1p_Total_biomass', 'log1p_Tillers',
                           ifelse(env_vars %in% log1p_vars,
                                  paste0('log1p_', env_vars), env_vars)),
                         c(plant_vars, env_vars))
response_name <- c(Shoot_dry_weight = 'Shoot_dry_weight',
                   Root_dry_weight = 'log1p_root',
                   Total_biomass = 'log1p_total',
                   Tillers = 'log_tillers')
transformation <- function(v) {
  if (v %in% log1p_vars) 'log1p'
  else 'Original'
}
get_response <- function(v) m[[response_col[[v]]]]

# ---- 2. Assumption checks and factorial ANOVAs -------------------------------

variables <- c(plant_vars, env_vars)
assumption_results <- dplyr::bind_rows(lapply(variables, function(v) {
  dat <- m
  dat$Y <- get_response(v)
  mod <- lm(Y ~ Soiltype * Treatment, data = dat)
  shapiro_p <- shapiro.test(residuals(mod))$p.value
  levene_p <- as.numeric(car::leveneTest(Y ~ Group, data = dat,
                                         center = median)[1, 'Pr(>F)'])
  data.frame(Variable = v, Transformation = transformation(v),
             Shapiro_p = shapiro_p, Levene_p = levene_p,
             Normality = ifelse(shapiro_p >= 0.05, 'Pass', 'Check'),
             Homogeneity = ifelse(levene_p >= 0.05, 'Pass', 'Check'))
}))
print(assumption_results, row.names = FALSE)
write_tbl(assumption_results, 'Figure_1_ANOVA_assumptions.csv')

stats <- dplyr::bind_rows(lapply(variables, function(v) {
  label <- if (v %in% plant_vars) response_name[[v]] else v
  fit_factor(get_response(v), m, label)
}))
write_tbl(stats, 'Figure_1_two_way_ANOVA_effects.csv')

# Descriptive statistics remain on the original count scale.
tillers_summary <- m %>%
  group_by(Soiltype, Treatment) %>%
  summarise(n = n(), Mean_tillers = mean(Tillers),
            SD_tillers = sd(Tillers),
            SE_tillers = SD_tillers / sqrt(n), .groups = 'drop')
write_tbl(tillers_summary, 'Figure_1_tillers_summary.csv')

# ---- 2a. Root mass fraction: biomass allocation -------------------------------
# RMF is the proportion of total dry biomass allocated to roots, calculated
# for each biological replicate rather than from treatment-mean biomasses.
# Analyse on the original 0-1 scale; check model assumptions below.
stopifnot(all(is.finite(m$Total_biomass) & m$Total_biomass > 0),
          all(is.finite(m$Root_dry_weight) & m$Root_dry_weight >= 0),
          all(is.finite(m$Shoot_dry_weight) & m$Shoot_dry_weight >= 0))
m$Root_mass_fraction <- m$Root_dry_weight / m$Total_biomass
stopifnot(all(is.finite(m$Root_mass_fraction)),
          all(m$Root_mass_fraction >= 0 & m$Root_mass_fraction <= 1))

rmf_summary <- m %>%
  group_by(Soiltype, Treatment) %>%
  summarise(n = n(),
            Mean_RMF = mean(Root_mass_fraction),
            SD_RMF = sd(Root_mass_fraction),
            SE_RMF = SD_RMF / sqrt(n),
            .groups = 'drop')
write_tbl(rmf_summary, 'Figure_1_root_mass_fraction_summary.csv')

# Match the same two-way factorial ANOVA and total-SS eta-squared approach
# used elsewhere in this script and in the Figure 2 effect-size summary.
rmf_model <- lm(Root_mass_fraction ~ Soiltype * Treatment, data = m)
rmf_stats <- fit_factor(m$Root_mass_fraction, m, 'Root_mass_fraction')
write_tbl(rmf_stats, 'Figure_1_root_mass_fraction_ANOVA.csv')

# Check residual normality and equality of variances among the nine groups.
rmf_shapiro <- shapiro.test(residuals(rmf_model))$p.value
rmf_levene <- as.numeric(car::leveneTest(
  Root_mass_fraction ~ Group, data = m, center = median)[1, 'Pr(>F)'])
rmf_assumptions <- data.frame(
  Variable = 'Root_mass_fraction', Transformation = 'Original',
  Shapiro_p = rmf_shapiro, Levene_p = rmf_levene,
  Normality = ifelse(rmf_shapiro >= 0.05, 'Pass', 'Check'),
  Homogeneity = ifelse(rmf_levene >= 0.05, 'Pass', 'Check'))
write_tbl(rmf_assumptions, 'Figure_1_root_mass_fraction_assumptions.csv')

cat('\nRoot mass fraction: factorial ANOVA\n')
print(rmf_stats, row.names = FALSE)
cat('\nRoot mass fraction: model assumptions\n')
print(rmf_assumptions, row.names = FALSE)
cat('\nRoot mass fraction: mean +/- SE by soil and amendment\n')
print(rmf_summary, row.names = FALSE)

# ---- 3. Dunnett comparisons against C_R --------------------------------------

stopifnot('C_R' %in% levels(m$Group))
ref_index <- match('C_R', levels(m$Group))

# Total biomass comparisons are made on the log1p scale. The plotted shoot
# and root biomass remain in grams, as in the original Figure 1.
mod_total <- lm(log1p_Total_biomass ~ Group, data = m)
total_dunnett_df <- as.data.frame(summary(
  emmeans::contrast(emmeans::emmeans(mod_total, ~ Group),
                    method = 'trt.vs.ctrl', ref = ref_index,
                    adjust = 'dunnett'), infer = c(TRUE, TRUE))) %>%
  mutate(Variable = 'Total_biomass', Analysis_scale = 'log1p')
write_tbl(total_dunnett_df, 'Figure_1A_total_biomass_Dunnett_vs_CR.csv')



# ---- 3a. Within-soil amendment comparisons for total biomass ------------------

# Fit the same factorial model used for the omnibus ANOVA.
# Total biomass is analysed on the log1p-transformed scale.
mod_total_factorial <- lm(
  log1p_Total_biomass ~ Soiltype * Treatment,
  data = m
)

# Estimate amendment means separately within each soil history.
emm_within_soil <- emmeans::emmeans(
  mod_total_factorial,
  ~ Treatment | Soiltype
)

# Identify mineral fertiliser (R) as the reference amendment.
r_index <- match('R', levels(m$Treatment))
stopifnot(!is.na(r_index))

# Compare J and V against R within each soil history.
# Dunnett adjustment is applied separately within each soil.
within_soil_dunnett <- emmeans::contrast(
  emm_within_soil,
  method = 'trt.vs.ctrl',
  ref = r_index,
  adjust = 'dunnett'
)

# Extract estimates, adjusted confidence intervals and p-values.
within_soil_biomass <- as.data.frame(
  summary(within_soil_dunnett,
          infer = c(TRUE, TRUE),
          adjust = 'dunnett')
) %>%
  transmute(
    Soil_history = as.character(Soiltype),
    Contrast = contrast,
    Estimate_log1p = estimate,
    SE = SE,
    df = df,
    Lower95_log1p = lower.CL,
    Upper95_log1p = upper.CL,
    t_ratio = t.ratio,
    p_Dunnett = p.value,
    Analysis_scale = 'log1p'
  )

# Export results.
write_tbl(
  within_soil_biomass,
  'Figure_1A_total_biomass_within_soil_Dunnett.csv'
)

print(within_soil_biomass)

total_stars <- total_dunnett_df %>%
  transmute(Group = factor(sub(' - C_R$', '', contrast), levels = groups),
            p = p.value,
            Stars = case_when(p < 0.001 ~ '***', p < 0.01 ~ '**',
                              p < 0.05 ~ '*', TRUE ~ ''))

# Use the same transformations as the factorial ANOVAs for soil comparisons.
soil_contrasts <- function(v) {
  dat <- m
  dat$Y <- get_response(v)
  mod <- lm(Y ~ Group, data = dat)
  z <- as.data.frame(summary(emmeans::contrast(
    emmeans::emmeans(mod, ~ Group), method = 'trt.vs.ctrl',
    ref = ref_index, adjust = 'dunnett'), infer = c(TRUE, TRUE)))
  z %>% transmute(Variable = v, Transformation = transformation(v),
                  Group = sub(' - C_R$', '', contrast),
                  difference = estimate, p = p.value,
                  lower = lower.CL, upper = upper.CL)
}
ct <- bind_rows(lapply(env_vars, soil_contrasts))
write_tbl(ct, 'Figure_1_soil_Dunnett_vs_CR.csv')

# ---- 3b. Within-soil amendment contrasts: selected soil properties ------------
# Compare all three amendment pairs (J-R, V-R, V-J) separately within each
# soil history. The Tukey adjustment controls family-wise error for the three
# comparisons WITHIN each soil history and response, not across all 12 families.
# Models use exactly the same response transformations as the factorial ANOVAs.
# Contrast estimates and their confidence intervals remain on the analysis
# scale (log1p for SOC and EC; original units for pH and Urease).

within_soil_vars <- c('SOC', 'pH', 'Urease', 'EC')
soil_units <- c(
  pH = 'pH units',
  EC = 'µS/cm',
  ORP = 'RmV',
  Fe = 'mg/kg',
  AP = 'mg/kg',
  NitrateN = 'mg/kg',
  AmmoniaN = 'mg/kg',
  TotalN = 'mg/kg',                  # Extractable total N
  SOC = '%',
  Dehydrogenase = 'µg TPF hr-1 g-1 soil',
  Phosphatase = 'µg pNP hr-1 g-1 soil',
  Urease = 'µg N hr-1 g-1 soil'
)
stopifnot(all(within_soil_vars %in% names(soil_units)),
          all(within_soil_vars %in% names(response_col)))

# Descriptive means are calculated from the ORIGINAL observations. These
# complement (rather than replace) model-based comparisons on the analysis scale.
within_soil_summary <- m %>%
  dplyr::select(Soiltype, Treatment, dplyr::all_of(within_soil_vars)) %>%
  tidyr::pivot_longer(cols = dplyr::all_of(within_soil_vars),
                      names_to = 'Variable', values_to = 'Value') %>%
  dplyr::group_by(Variable, Soiltype, Treatment) %>%
  dplyr::summarise(n = dplyr::n(),
                   Mean = mean(Value), SD = sd(Value),
                   SE = SD / sqrt(n), .groups = 'drop') %>%
  dplyr::mutate(Unit = unname(soil_units[Variable]),
                Analysis_scale = vapply(Variable, transformation, character(1))) %>%
  dplyr::select(Variable, Unit, Analysis_scale, Soiltype, Treatment,
                n, Mean, SD, SE)
write_tbl(within_soil_summary,
          'Figure_1_soil_within_soil_descriptive_summary.csv')

within_soil_tukey <- dplyr::bind_rows(lapply(within_soil_vars, function(v) {
  dat <- m
  dat$Y <- get_response(v)
  mod <- lm(Y ~ Soiltype * Treatment, data = dat)
  # Conditioning on Soiltype gives separate amendment contrasts within C, N, O.
  emm <- emmeans::emmeans(mod, ~ Treatment | Soiltype)
  res <- as.data.frame(summary(
    pairs(emm, adjust = 'tukey'),
    infer = c(TRUE, TRUE), adjust = 'tukey'
  ))
  res %>%
    dplyr::transmute(
      Variable = v,
      Unit = unname(soil_units[v]),
      Analysis_scale = transformation(v),
      Soil_history = as.character(Soiltype),
      Contrast = contrast,
      Estimate = estimate,
      SE = SE, df = df,
      Lower95 = lower.CL, Upper95 = upper.CL,
      t_ratio = t.ratio,
      p_Tukey = p.value
    )
}))

# Four responses x three soils x three pairwise amendment comparisons = 36 rows.
stopifnot(nrow(within_soil_tukey) == 36L)
write_tbl(within_soil_tukey,
          'Figure_1_soil_within_soil_Tukey.csv')

cat('\nWithin-soil amendment comparisons for SOC, pH, urease and EC (Tukey):\n')
print(within_soil_tukey, row.names = FALSE)

# ---- 4. Figure 1A: shoot and root biomass ------------------------------------
biomass_sum <- m |> 
  group_by(Soiltype, Treatment) |> 
  summarise(mean_biomass = mean(Total_biomass),
            n = length(Total_biomass),
            sd = sd(Total_biomass),
            se = sd/sqrt(n))
write_tbl(biomass_sum, "Figure_1A_biomass_sum.csv")

s <- m %>%
  group_by(Group) %>%
  summarise(shoot = mean(Shoot_dry_weight),
            shoot_se = sd(Shoot_dry_weight) / sqrt(n()),
            root = mean(Root_dry_weight),
            root_se = sd(Root_dry_weight) / sqrt(n()), .groups = 'drop') %>%
  left_join(total_stars, by = 'Group') %>%
  mutate(Stars = tidyr::replace_na(Stars, ''),
         total_label_y = shoot + shoot_se +
           0.35 * max(shoot + shoot_se, na.rm = TRUE))
write_tbl(s %>% select(Group, p, Stars, total_label_y),
          'Figure_1A_total_biomass_Dunnett_annotations.csv')

a <- ggplot(s, aes(Group)) +
  geom_col(aes(y = shoot), fill = '#228B22', width = 0.65) +
  geom_errorbar(aes(ymin = shoot - shoot_se, ymax = shoot + shoot_se),
                width = 0.2) +
  geom_col(aes(y = -root), fill = '#8B4513', width = 0.65) +
  geom_errorbar(aes(ymin = -root - root_se, ymax = -root + root_se),
                width = 0.2) +
  geom_point(data = m, aes(y = Shoot_dry_weight),
             position = position_jitter(width = 0.13, seed = 123),
             size = 1.8, alpha = 0.55) +
  geom_point(data = m, aes(y = -Root_dry_weight),
             position = position_jitter(width = 0.13, seed = 123),
             size = 1.8, alpha = 0.55) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 1.5, linetype = 'dashed', colour = 'grey60') +
  geom_text(aes(y = total_label_y, label = Stars), size = 6,
            fontface = 'bold') +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.10))) +
  labs(x = 'Soil history × Amendment', y = 'Wheat biomass (g)') +
  theme_fig() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ---- 5. Figure 1B: soil properties and enzymes -------------------------------

env_labels <- c(AP       = 'Available P', 
                ORP      = 'Oxidation-reduction potential',
                EC       = 'Electrical conductivity', 
                NitrateN = 'Nitrate N',
                AmmoniaN = 'Ammonia N', 
                TotalN   = 'Total extractable N',
                SOC      = 'Soil organic C')

# Row order in Figure 1B, specified from top to bottom.
figure1b_order <- c('SOC', 
                    'TotalN', 
                    'NitrateN', 
                    'AmmoniaN', 
                    'AP', 
                    'pH', 
                    'EC',
                    'Phosphatase', 
                    'Urease', 
                    'Dehydrogenase', 
                    'ORP', 
                    'Fe')
stopifnot(setequal(figure1b_order, env_vars))

# Convert row names to numeric positions to allow a thin annotation strip
# above the heatmap without adding a full-height thirteenth row.
figure1b_levels <- rev(figure1b_order)

# Colours show Z-scores of group means on the ORIGINAL measurement scale.
# Stars reflect Dunnett contrasts on the specified transformed scale.
heat <- m %>%
  select(Group, all_of(env_vars)) %>%
  pivot_longer(-Group, names_to = 'Variable', values_to = 'Value') %>%
  group_by(Variable, Group) %>%
  summarise(Mean = mean(Value), .groups = 'drop') %>%
  group_by(Variable) %>%
  mutate(Z = if (sd(Mean) > 0) (Mean - mean(Mean)) / sd(Mean) else 0) %>%
  ungroup() %>%
  left_join(ct %>% select(Variable, Group, p), by = c('Variable', 'Group')) %>%
  mutate(stars = case_when(is.na(p) ~ '', p < .001 ~ '***',
                           p < .01 ~ '**', p < .05 ~ '*', TRUE ~ ''),
         Variable = factor(Variable, levels = figure1b_levels),
         Row = as.integer(Variable),
         Group = factor(Group, levels = groups))
write_tbl(heat, 'Figure_1_soil_heatmap_values.csv')

# Narrow, borderless annotation strip. The three history labels are centred
# above their respective blocks of three amendment columns.
soil_strip <- m %>%
  dplyr::distinct(Group, Soiltype) %>%
  dplyr::mutate(Group = factor(Group, levels = groups)) %>%
  dplyr::arrange(Group)
stopifnot(nrow(soil_strip) == length(groups),
          !anyNA(soil_colors[as.character(soil_strip$Soiltype)]))

history_labels <- data.frame(
  Group = factor(c('C_J', 'N_J', 'O_J'), levels = groups),
  Label = c('Conventional', 'Natural', 'Organic')
)
# Use the central column of each history group regardless of the amendment
# ordering within the three-column block.
history_labels$Group <- factor(groups[c(2, 5, 8)], levels = groups)

b <- ggplot(heat, aes(Group, Row, fill = Z)) +
  geom_tile(colour = 'grey75', linewidth = .4, height = 0.98) +
  geom_text(aes(label = stars), size = 6, colour = 'black', fontface = 'bold') +
  scale_y_continuous(
    breaks = seq_along(figure1b_levels),
    labels = function(y) {
      x <- figure1b_levels[as.integer(y)]
      ifelse(x %in% names(env_labels), env_labels[x], x)
    },
    limits = c(0.5, 13.45),
    expand = expansion(mult = 0)
  ) +
  scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B',
                       midpoint = 0, name = 'Mean z-score') +
  labs(x = 'Soil history × Amendment', y = NULL) +
  theme_minimal(base_size = 17) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14),
        legend.position = 'right')

# Thin coloured tiles, no outlines or letters inside the strip.
for (soil in soil_levels) {
  b <- b + geom_tile(
    data = dplyr::filter(soil_strip, Soiltype == soil),
    aes(x = Group, y = 12.73),
    inherit.aes = FALSE,
    width = 1, height = 0.18,
    fill = unname(soil_colors[soil]),
    colour = NA
  )
}

# Full history names above the strip, centred over each group of columns.
b <- b + geom_text(
  data = history_labels,
  aes(x = Group, y = 13.13, label = Label),
  inherit.aes = FALSE,
  size = 5.5, fontface = 'plain', colour = 'black'
)

# ---- 6. Save figures ---------------------------------------------------------

fig <- (a | b) + plot_layout(widths = c(1, 0.8)) +
  plot_annotation(tag_levels = 'A')
save_fig(fig, 'Figure_1.png', 16, 8)
# save_fig(a, 'Figure_1A_biomass.png', 10, 7)
# save_fig(b, 'Figure_1B_soil_heatmap.png', 12, 7)
print(fig)
