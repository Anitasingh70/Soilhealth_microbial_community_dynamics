# -----------------------------------------------------------------------------
# FIGURE 5 | EcoPlate substrate utilisation
# -----------------------------------------------------------------------------

source("scripts/00_common.R")

a <- ecoplate_auc()

d <- a$long %>%
  rename(Substrate_group = Group)

# -----------------------------------------------------------------------------
# 1. Prepare substrate-group data
# -----------------------------------------------------------------------------
# Biological replicate (plate) is the experimental unit.
# Individual substrates are not independent biological replicates.

class_plate <- d %>%
  group_by(Plate_ID,
           Soiltype,
           Amendment,
           Treatment,
           Substrate_group) %>%
  summarise(Mean_AUC = mean(AUC),
            .groups = "drop")

class_sum <- class_plate %>%
  group_by(Soiltype,
           Amendment,
           Substrate_group) %>%
  summarise(n = n(),
            mean = mean(Mean_AUC),
            se = sd(Mean_AUC) / sqrt(n()),
            .groups = "drop")

write_tbl(class_sum, "Figure_5_substrate_class_summary.csv")

# -----------------------------------------------------------------------------
# 2. Substrate-group factorial ANOVAs

st <- class_plate %>%
  group_by(Substrate_group) %>%
  group_modify(~ {
    
    mod <- lm(Mean_AUC ~ Soiltype * Amendment,
              data = .x)
    
    z <- as.data.frame(anova(mod))
    
    tibble(p_history = z$`Pr(>F)`[1],
           p_amendment = z$`Pr(>F)`[2],
           p_interaction = z$`Pr(>F)`[3])
    
  }) %>%
  ungroup() %>%
  mutate(
    # BH-FDR correction across substrate groups,
    # separately for each factorial term.
    q_history = p.adjust(p_history, method = "BH"),
    q_amendment = p.adjust(p_amendment, method = "BH"),
    q_interaction = p.adjust(p_interaction, method = "BH")
  )

write_tbl(st, "Figure_5_substrate_class_ANOVA.csv")

# -----------------------------------------------------------------------------
# 3. Total EcoPlate activity and factorial ANOVA

total <- a$long %>%
  group_by(Plate_ID,
           Soiltype,
           Amendment) %>%
  summarise(Total_AUC = sum(AUC),
            .groups = "drop")

mod_total <- lm(Total_AUC ~ Soiltype * Amendment,
                data = total)

st2 <- as.data.frame(anova(mod_total)) %>%
  tibble::rownames_to_column("Effect")

write_tbl(st2, "Figure_5_total_AUC_ANOVA.csv")

# -----------------------------------------------------------------------------
# 4. Function for formatting significant factorial effects
# -----------------------------------------------------------------------------
# Display only effects with p or q < 0.05.
# Values < 0.001 are reported as such.

format_sig <- function(value, label, symbol = "p") {
  
  if (is.na(value) || value >= 0.05) {
    return(NA_character_)
  }
  
  value_text <- if (value < 0.001) {
    "< 0.001"
  } else {
    paste0("= ", sprintf("%.3f", value))
  }
  
  paste0(label, ": ", symbol, " ", value_text)
}

# -----------------------------------------------------------------------------
# 5. Prepare annotations for Panel A
# -----------------------------------------------------------------------------
# Panel A uses unadjusted factorial ANOVA p-values,
# since there is one response variable (total AUC).

total_effects <- st2 %>%
  filter(Effect %in% c("Soiltype",
                       "Amendment",
                       "Soiltype:Amendment"))

total_effect_labels <- c(
  format_sig(total_effects$`Pr(>F)`[match("Soiltype", total_effects$Effect)],
             " History"),
  
  format_sig(total_effects$`Pr(>F)`[match("Amendment", total_effects$Effect)],
             " Amendment"),
  
  format_sig(total_effects$`Pr(>F)`[match("Soiltype:Amendment", total_effects$Effect)],
             " H × A"))

total_annotation <- data.frame(x = -Inf,
                               y = Inf,
                               label = paste(na.omit(total_effect_labels),
                                             collapse = "\n"))

show_total_annotation <- nzchar(total_annotation$label)

# -----------------------------------------------------------------------------
# 6. Prepare annotations for Panel B
# -----------------------------------------------------------------------------
# Panel B uses BH-FDR-adjusted q-values.
# Each substrate group receives its own annotation.

class_annotations <- st %>%
  rowwise() %>%
  mutate(label = paste(
    na.omit(c(format_sig(q_history, "History", "q"),
              format_sig(q_amendment, "Amendment", "q"),
              format_sig(q_interaction, "H × A", "q"))),
    collapse = "\n")) %>%
  ungroup() %>%
  filter(nzchar(label)) %>%
  mutate(x = -Inf,
         y = Inf)

write_tbl(class_annotations, "Figure_5_significant_factorial_effects.csv")

# -----------------------------------------------------------------------------
# 7. Figure typography
# Figure 1 is exported at 16 inches wide; Figure 5 is 21 inches wide.
# Scale Figure 1's theme_fig() typography by 21/16 so that the labels
# have approximately the same apparent size when the PNGs are viewed
# or inserted into a manuscript at a common display width.
# Figure 1: axis titles 20 pt; ticks/labels 14 pt; legend 17/14 pt.

base_font_size    <- 24
axis_title_size   <- 26
axis_text_size    <- 21
facet_title_size  <- 21
legend_title_size <- 26
legend_text_size  <- 24
panel_tag_size    <- 32
annotation_size   <- 8

theme_common <- theme(
  text         = element_text(size = base_font_size),
  axis.title   = element_text(size = axis_title_size,  colour = "black"),
  axis.text    = element_text(size = axis_text_size,   colour = "black"),
  strip.text   = element_text(size = facet_title_size, colour = "black"),
  legend.title = element_text(size = legend_title_size),
  legend.text  = element_text(size = legend_text_size),
  plot.tag     = element_text(size = panel_tag_size, face = "plain"),
  panel.grid   = element_blank())

# -----------------------------------------------------------------------------
# 8. Panel A: Total EcoPlate activity

p2 <- ggplot(total,
             aes(x = Amendment,
                 y = Total_AUC,
                 fill = Soiltype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.65) +
  geom_point(position = position_jitterdodge(
    jitter.width = 0.1, dodge.width = 0.75, seed = 123),
    size = 3, show.legend = FALSE) +
  scale_fill_manual(values = soil_colors,
                    labels = soil_names,
                    name = "Soil history") +
  scale_x_discrete(labels = c(R = "100% RDF",
                              J = "Jeevamrit",
                              V = "Vermicompost")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.40))) +
  labs(x = "Amendment",
       y = "Total substrate\nutilisation (AUC)") +
  theme_fig() +
  theme_common +
  # Show clean, fully coloured boxplot keys in the shared Panel A legend.
  guides(fill = guide_legend(override.aes = list(shape = NA, alpha = 1))) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    axis.title.y = element_text(margin = margin(r = 8)),
    # Reserve room for the independently positioned A label above the plot.
    # Do not use a large left margin or a negative axis-title margin.
    plot.margin = margin(t = 55, r = 18, b = 12, l = 30),
    legend.position = 'right',
    legend.direction = 'vertical'
  )

# Add significant factorial effects in the upper-left corner
if (show_total_annotation) {
  
  p2 <- p2 +
    geom_text(data = total_annotation,
              aes(x = x,
                  y = y,
                  label = label),
              inherit.aes = FALSE,
              hjust = -0.02,
              vjust = 1.15,
              size = annotation_size,
              lineheight = 1.15,
              colour = "black")
}

# -----------------------------------------------------------------------------
# 9. Panel B: Substrate-group utilisation

p1 <- ggplot(class_sum,
             aes(x = Amendment,
                 y = mean,
                 colour = Soiltype,
                 group = Soiltype)) +
  geom_point(position = position_dodge(0.55), size = 3.5) +
  geom_errorbar(aes(ymin = mean - se,
                    ymax = mean + se),
                width = 0.15, linewidth = 0.7, position = position_dodge(0.55)) +
  facet_wrap(~ Substrate_group, scales = "free_y", ncol = 3) +
  scale_colour_manual(values = soil_colors,
                      labels = soil_names,
                      name = "Soil history") +
  scale_x_discrete(labels = c(R = "R",
                              J = "J",
                              V = "V")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  labs(x = "Amendment",
       y = "Mean substrate utilisation (AUC)") +
  theme_fig() +
  theme_common +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.position = "bottom")

# Add annotations only to substrate groups with significant effects
if (nrow(class_annotations) > 0) {
  
  p1 <- p1 +
    geom_text(data = class_annotations,
              aes(x = x,
                  y = y,
                  label = label),
              inherit.aes = FALSE,
              hjust = -0.08,
              vjust = 1.2,
              size = annotation_size,
              lineheight = 1.1,
              colour = "black")
}

# -----------------------------------------------------------------------------
# 10. Individual-substrate profiles for the main Figure 5B
# -----------------------------------------------------------------------------
# Each plate is a biological replicate. Substrate ranking is descriptive and
# based on absolute mean AUC, NOT on relative proportions or significance tests.
# This preserves differences in both substrate preference and total activity.

substrate_plate <- d %>%
  group_by(Plate_ID, Soiltype, Amendment, Substrate, Substrate_group) %>%
  summarise(AUC = mean(AUC), .groups = 'drop')

# Substrate-specific factorial ANOVAs. Compute these before plotting so their
# BH-adjusted significance can also appear beside the heatmap row labels.
# The plate is the experimental unit, and correction is applied separately
# across the 31 substrates for each factorial effect.
sub_stats <- substrate_plate %>%
  group_by(Substrate) %>%
  group_modify(~ {
    mod <- lm(AUC ~ Soiltype * Amendment, data = .x)
    z <- as.data.frame(anova(mod))
    ss_total <- sum(z$`Sum Sq`, na.rm = TRUE)
    tibble(
      p_history = z$`Pr(>F)`[1],
      p_amendment = z$`Pr(>F)`[2],
      p_interaction = z$`Pr(>F)`[3],
      eta_history = z$`Sum Sq`[1] / ss_total,
      eta_amendment = z$`Sum Sq`[2] / ss_total,
      eta_interaction = z$`Sum Sq`[3] / ss_total
    )
  }) %>%
  ungroup() %>%
  mutate(
    q_history = p.adjust(p_history, method = 'BH'),
    q_amendment = p.adjust(p_amendment, method = 'BH'),
    q_interaction = p.adjust(p_interaction, method = 'BH'),
    eta_main = eta_history + eta_amendment
  ) %>%
  arrange(desc(eta_main), desc(eta_history), desc(eta_amendment))

write_tbl(sub_stats, 'Figure_S_EcoPlate_individual_substrate_ANOVA.csv')

# Stars denote significant *omnibus* factorial effects for a substrate, not
# significance of individual heatmap cells or differences from a control.
sig_stars <- function(q) {
  dplyr::case_when(
    !is.na(q) & q < 0.001 ~ '***',
    !is.na(q) & q < 0.01 ~ '**',
    !is.na(q) & q < 0.05 ~ '*',
    TRUE ~ ''
  )
}

substrate_labels <- sub_stats %>%
  mutate(
    H = sig_stars(q_history),
    A = sig_stars(q_amendment),
    I = sig_stars(q_interaction),
    Effect_stars = paste0(
      if_else(nzchar(H), paste0('H', H), ''),
      if_else(nzchar(A), paste0(' A', A), ''),
      if_else(nzchar(I), paste0(' I', I), '')
    ),
    Display_label = paste0(Substrate, if_else(nzchar(Effect_stars),
                                            paste0('  [', trimws(Effect_stars), ']'), ''))
  ) %>%
  select(Substrate, Display_label, H, A, I, q_history, q_amendment, q_interaction)

stopifnot(!anyDuplicated(substrate_labels$Substrate))
label_lookup <- setNames(substrate_labels$Display_label, substrate_labels$Substrate)
write_tbl(substrate_labels, 'Figure_5_individual_substrate_significance_labels.csv')

substrate_heat <- substrate_plate %>%
  group_by(Soiltype, Amendment, Substrate, Substrate_group) %>%
  summarise(n_plates = n(), Mean_AUC = mean(AUC),
            SE_AUC = sd(AUC) / sqrt(n()), .groups = 'drop') %>%
  mutate(Group = factor(paste(Soiltype, Amendment, sep = '_'),
                        levels = groups)) %>%
  group_by(Group) %>%
  arrange(desc(Mean_AUC), Substrate, .by_group = TRUE) %>%
  mutate(Rank = row_number(), Top3 = Rank <= 3L) %>%
  ungroup()

stopifnot(nrow(substrate_heat) == 31L * length(groups),
          all(substrate_heat$n_plates == 3L),
          all(is.finite(substrate_heat$Mean_AUC)),
          all(substrate_heat$Mean_AUC >= 0),
          all(table(substrate_heat$Group) == 31L),
          all(vapply(split(substrate_heat$Top3, substrate_heat$Group),
                     sum, integer(1)) == 3L))

# Rank substrate groups by their overall mean AUC (highest first), then
# rank individual substrates within each group by their overall mean AUC.
# AUC is averaged equally across the nine treatment combinations; using the
# MEAN rather than SUM also allows comparison of groups of different sizes.
# This is a common descriptive ordering, not a separate ranking per treatment.
substrate_rows <- substrate_heat %>%
  group_by(Substrate, Substrate_group) %>%
  summarise(Overall_AUC = mean(Mean_AUC), .groups = 'drop')

group_auc_order <- substrate_rows %>%
  group_by(Substrate_group) %>%
  summarise(Mean_group_AUC = mean(Overall_AUC),
            N_substrates = n(), .groups = 'drop') %>%
  arrange(desc(Mean_group_AUC), Substrate_group)

substrate_class_order <- as.character(group_auc_order$Substrate_group)
write_tbl(group_auc_order, 'Figure_5_substrate_group_AUC_ranking.csv')

substrate_rows <- substrate_rows %>%
  mutate(Substrate_group = factor(Substrate_group,
                                  levels = substrate_class_order)) %>%
  arrange(Substrate_group, desc(Overall_AUC), Substrate)

stopifnot(!anyNA(substrate_rows$Substrate_group),
          !anyDuplicated(substrate_rows$Substrate))

substrate_heat <- substrate_heat %>%
  mutate(Substrate_group = factor(Substrate_group,
                                   levels = substrate_class_order),
         Substrate = factor(Substrate,
                            levels = rev(as.character(substrate_rows$Substrate))))

write_tbl(substrate_heat, 'Figure_5_individual_substrate_heatmap_values.csv')
write_tbl(substrate_heat %>%
            filter(Top3) %>%
            arrange(Group, Rank) %>%
            select(Group, Rank, Substrate, Substrate_group,
                   Mean_AUC, SE_AUC, n_plates),
          'Figure_5_top3_substrates_by_treatment.csv')

# Consistent scale across all 31 substrates and all nine combinations.
# Pale wells indicate little colour development; dark purple corresponds to
# stronger tetrazolium-dye reduction (higher recorded AUC).
# Black dots (white outline) denote the three highest-AUC substrates within
# each treatment combination. They do not indicate statistical significance.
category_labels <- c(
  'Carbohydrates' = 'Carbohydrates',
  'Amino acids' = 'Amino acids',
  'Carboxylic and acetic acids' = 'Carboxylic\nand acetic acids',
  'Polymers' = 'Polymers',
  'Amines' = 'Amines',
  'Phenolic compounds' = 'Phenolic\ncompounds'
)

p_heat <- ggplot(substrate_heat,
                 aes(x = Group, y = Substrate, fill = Mean_AUC)) +
  geom_tile(colour = 'white', linewidth = 0.35) +
  geom_point(data = filter(substrate_heat, Top3),
             shape = 21, size = 3.5, stroke = 0.4,
             fill = 'white', colour = 'black') +
  facet_grid(Substrate_group ~ ., scales = 'free_y', space = 'free_y',
             labeller = labeller(Substrate_group = category_labels)) +
  scale_x_discrete(drop = FALSE, expand = expansion(add = 0)) +
  scale_y_discrete(drop = TRUE,
                   labels = function(x) unname(label_lookup[as.character(x)]),
                   expand = expansion(add = 0)) +
  scale_fill_gradient(low = '#F8F6FA', high = '#54278F',
                      limits = c(0, NA),
                      name = 'Mean substrate\nAUC') +
  # Explanation of stars and dots is provided in the manuscript figure legend.
  labs(x = 'Soil history × Amendment', y = NULL) +
  theme_minimal(base_size = base_font_size) +
  theme_common +
  theme(panel.grid = element_blank(),
        panel.spacing.y = grid::unit(1.5, 'mm'),
        panel.border = element_rect(colour = 'grey65', fill = NA,
                                    linewidth = 0.35),
        strip.background = element_rect(fill = 'grey94', colour = NA),
        strip.text.y = element_text(angle = 0, size = facet_title_size, colour = 'black',
                                    face = 'plain'),
        axis.text.y = element_text(size = axis_text_size, colour = 'black'),
        axis.text.x = element_text(size = axis_text_size, angle = 45,
                                   hjust = 1, colour = 'black'),
        axis.title.x = element_text(size = axis_title_size),
        legend.position = 'right',
        legend.title = element_text(size = legend_title_size),
        legend.text = element_text(size = legend_text_size),
        plot.margin = margin(6, 8, 5, 6))

# Preserve the substrate-GROUP activity plot as a supplementary figure.
# Its factorial ANOVA and BH-FDR annotations are unchanged.
p_group_supp <- p1 + theme(legend.position = 'right')
save_fig(p_group_supp, 'Figure_S_EcoPlate_substrate_groups.png', 16, 10)

# -----------------------------------------------------------------------------
# 11. Combine and save Figure 5
# -----------------------------------------------------------------------------
# Both complete plots occupy the FULL canvas width, without a separate legend
# column or patchwork alignment of their very different y-axis label widths.
# Panel A retains its colour legend INSIDE its own full-width plot.
# Panel tags are added once at fixed canvas coordinates: identical x for A/B.
# The enlarged top margins in p2 and p_heat leave space for these tags.

panel_A <- p2 + labs(tag = NULL)

# ---- Figure 5B soil-history annotation ---------------------------------------
# Add a separate, narrow row to the heatmap's ggplot gtable. Unlike a separate
# ggplot arranged above the heatmap, this uses the heatmap PANEL's exact left
# and right boundaries, so tiles stay aligned with the nine treatment columns
# despite the long substrate labels, facet strips and right-hand legend.
# Uses the soil palette and full history names from scripts/00_common.R.
stopifnot(length(groups) == 9L,
          identical(sub('_.*$', '', groups), rep(as.character(soil_levels), each = 3L)),
          !anyNA(soil_colors[soil_levels]),
          !anyNA(soil_names[soil_levels]))

history_tile_colours <- unname(soil_colors[sub('_.*$', '', groups)])
history_bar_grob <- grid::grobTree(
  grid::rectGrob(
    x = grid::unit((seq_along(groups) - 0.5) / length(groups), 'npc'),
    y = grid::unit(2.9, 'mm'),
    width = grid::unit(1 / length(groups), 'npc'),
    height = grid::unit(1.8, 'mm'),
    gp = grid::gpar(fill = history_tile_colours, col = NA)),
  grid::textGrob(
    label = unname(soil_names[soil_levels]),
    x = grid::unit(c(1.5, 4.5, 7.5) / 9, 'npc'),
    y = grid::unit(7.5, 'mm'),
    gp = grid::gpar(fontsize = 20, col = 'black'))
)

panel_B <- ggplot2::ggplotGrob(p_heat + labs(tag = NULL))
heat_panel_layout <- panel_B$layout[grepl('^panel', panel_B$layout$name), , drop = FALSE]
stopifnot(nrow(heat_panel_layout) >= 1L)
top_panel <- heat_panel_layout[which.min(heat_panel_layout$t), , drop = FALSE]

# Insert immediately above the first heatmap facet panel. Existing rows shift
# down by one; the inserted annotation occupies the old panel's row index.
panel_B <- gtable::gtable_add_rows(
  panel_B, heights = grid::unit(11, 'mm'), pos = top_panel$t - 1L)
panel_B <- gtable::gtable_add_grob(
  panel_B, grobs = history_bar_grob,
  t = top_panel$t, b = top_panel$t,
  l = top_panel$l, r = top_panel$r,
  clip = 'off', name = 'soil_history_annotation')

# Relative heights control how much vertical space each full-width panel gets.
height_A <- 1.5
height_B <- 4.2

panel_stack <- cowplot::plot_grid(
  panel_A, panel_B,
  ncol = 1,
  rel_heights = c(height_A, height_B),
  align = 'none'
)

# The top of Panel B is at height_B / (height_A + height_B) of the full canvas.
# Both labels have precisely the same x coordinate in the final figure.
label_x <- 0.012
label_offset <- 0.008

fig <- cowplot::ggdraw() +
  cowplot::draw_plot(panel_stack, x = 0, y = 0, width = 1, height = 1) +
  cowplot::draw_plot_label(
    label = c('A', 'B'),
    x = c(label_x, label_x),
    y = c(1 - label_offset,
          height_B / (height_A + height_B) - label_offset),
    hjust = 0, vjust = 1,
    size = panel_tag_size,
    fontface = 'plain'
  )

save_fig(fig, 'Figure_5.png', 21, 20)
print(fig)

# -----------------------------------------------------------------------------
# 12. Multivariate analysis for Figure 2
# -----------------------------------------------------------------------------
# Hellinger transformation of plate-level substrate-use profiles
stopifnot(all(rowSums(a$matrix) > 0))

mat <- sqrt(sweep(a$matrix, 1, rowSums(a$matrix), "/"))

# Treatment must represent amendment only (R, J, V).
# The original EcoPlate Treatment column contains the
# combined soil-amendment identifiers.

meta_ec <- a$metadata %>%
  transmute(Plate_ID = as.character(Plate_ID),
            Soiltype = factor(Soiltype, levels = soil_levels),
            Treatment = factor(Amendment, levels = amend_levels))

# Ensure metadata and abundance matrix correspond
stopifnot(identical(rownames(mat), meta_ec$Plate_ID),
          !anyNA(meta_ec$Soiltype),
          !anyNA(meta_ec$Treatment))

# Factorial PERMANOVA: Soiltype * Treatment
set.seed(123)

per <- fit_permanova(dist(mat),
                     meta_ec,
                     "Substrate-use profile",
                     9999)

print(per$raw)

write_tbl(as.data.frame(per$raw) %>%
            tibble::rownames_to_column("Term"),
          "Figure_5_PERMANOVA.csv")

# Check dispersion differences that could influence PERMANOVA interpretation.
set.seed(123)
plate_disp <- data.frame(
  Factor = c('Soiltype', 'Treatment'),
  p = c(vegan::permutest(vegan::betadisper(dist(mat), meta_ec$Soiltype),
                        permutations = 9999)$tab[1, 'Pr(>F)'],
        vegan::permutest(vegan::betadisper(dist(mat), meta_ec$Treatment),
                        permutations = 9999)$tab[1, 'Pr(>F)'])
)
write_tbl(plate_disp, 'Figure_5_PERMDISP.csv')

# -----------------------------------------------------------------------------
# SUPPLEMENTARY FIGURE | EcoPlate AUC for individual substrates
#
# One facet per substrate, ordered by combined eta-squared for
# soil history and amendment.
#
# Strip colour identifies substrate group.
# Two legends are displayed on the right:
#   1. Soil history
#   2. Substrate group
# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# S1. Identify the individual substrate column

# -----------------------------------------------------------------------------
# S2. Plate-level AUC for each individual substrate

sub_plate <- d %>%
  group_by(Plate_ID,
           Soiltype,
           Amendment,
           Treatment,
           Substrate) %>%
  summarise(AUC = mean(AUC),
            .groups = "drop")

sub_sum <- sub_plate %>%
  group_by(Soiltype,
           Amendment,
           Substrate) %>%
  summarise(n = n(),
            mean = mean(AUC),
            se = sd(AUC) / sqrt(n()),
            .groups = "drop")

write_tbl(sub_sum, "Figure_S_EcoPlate_individual_substrate_summary.csv")

# -----------------------------------------------------------------------------
# S3. Two-way ANOVA for each substrate
# -----------------------------------------------------------------------------
# Eta-squared is calculated from the ANOVA sums of squares.
# This retains the sequential ANOVA approach used in Figure 5.

# The substrate-level ANOVAs and BH-adjusted q-values were calculated
# before the main heatmap; reuse sub_stats for supplementary plots.


# -----------------------------------------------------------------------------
# S4. Order substrates by explained variance

substrate_order <- as.character(sub_stats$Substrate)

sub_sum <- sub_sum %>%
  mutate(Substrate = factor(as.character(Substrate),
                            levels = substrate_order))

sub_stats <- sub_stats %>%
  mutate(Substrate = factor(as.character(Substrate),
                            levels = substrate_order))

# -----------------------------------------------------------------------------
# S5. Map substrates to substrate groups

substrate_groups <- d %>%
  dplyr::select(Substrate,
                Substrate_group) %>%
  distinct() %>%
  mutate(Substrate = factor(as.character(Substrate),
                            levels = substrate_order)) %>%
  arrange(Substrate)

# Ensure each substrate has exactly one substrate-group classification
stopifnot(nrow(substrate_groups) == length(substrate_order),
          !anyDuplicated(substrate_groups$Substrate),
          !anyNA(substrate_groups$Substrate_group))

# -----------------------------------------------------------------------------
# S6. Substrate-group colours

group_colours <- c("Carbohydrates"                 = "#F0AB00",
                   "Amino acids"                   = "#2A6EBB",
                   "Carboxylic and acetic acids"   = "#C50086",
                   "Polymers"                      = "#7D5CC6",
                   "Amines"                        = "red",
                   "Phenolic compounds"            = "#E37222")

# Check the group names actually present.
observed_groups <- unique(as.character(substrate_groups$Substrate_group))

# If labels differ from the standard names, assign colours to
# those categories so no facets are left without a fill.
missing_groups <- setdiff(observed_groups, names(group_colours))

if (length(missing_groups) > 0) {
  
  warning("Substrate groups not found in the standard colour palette: ",
          paste(missing_groups, collapse = ", "),
          ". Additional colours have been assigned.")
  
  extra_colours <- grDevices::hcl.colors(length(missing_groups),
                                         palette = "Set 3")
  
  names(extra_colours) <- missing_groups
  
  group_colours <- c(group_colours, extra_colours)
}

# Retain only observed groups, in their existing order.
group_colours <- group_colours[observed_groups]

# Match facet strip fills to the substrate order.
strip_fills <- unname(
  group_colours[as.character(substrate_groups$Substrate_group)])

stopifnot(length(strip_fills) == length(substrate_order),
          !anyNA(strip_fills))

# -----------------------------------------------------------------------------
# S7. Annotation text for each substrate

fmt_q <- function(x) {
  ifelse(is.na(x),
         "NA",
         ifelse(x < 0.001, "<0.001", sprintf("%.3f", x)))
}

sub_annotations <- sub_stats %>%
  mutate(label = paste0("H: q = ", fmt_q(q_history),
                        "\nA: q = ", fmt_q(q_amendment),
                        "\nH×A: q = ", fmt_q(q_interaction)),
         x = -Inf,
         y = Inf)

write_tbl(sub_annotations, "Figure_S_EcoPlate_individual_substrate_annotations.csv")

# -----------------------------------------------------------------------------
# S8. Supplementary substrate plot

p_sub <- ggplot(sub_sum,
                aes(x = Amendment,
                    y = mean,
                    colour = Soiltype,
                    group = Soiltype)) +
  geom_point(position = position_dodge(0.55), size = 1.8) +
  geom_errorbar(aes(ymin = mean - se,
                    ymax = mean + se),
                width = 0.15,
                linewidth = 0.45,
                position = position_dodge(0.55)) +
  # BH-FDR-corrected ANOVA results in the top-left of each facet
  geom_text(data = sub_annotations,
            aes(x = x,
                y = y,
                label = label),
            inherit.aes = FALSE,
            hjust = -0.04,
            vjust = 1.12,
            size = 2.3,
            lineheight = 0.95,
            colour = "black") +
  # Coloured facet strips corresponding to substrate group
  ggh4x::facet_wrap2(~ Substrate,
                     scales = "free_y",
                     ncol = 5,
                     strip = ggh4x::strip_themed(
                       background_x = ggh4x::elem_list_rect(
                         fill = strip_fills,
                         colour = "grey30",
                         linewidth = 0.2),
                       text_x = ggh4x::elem_list_text(
                         colour = rep("black", length(strip_fills)),
                         face = rep("plain", length(strip_fills)),
                         size = rep(9, length(strip_fills))))) +
  scale_colour_manual(values = soil_colors,
                      labels = soil_names,
                      name = "Soil history") +
  scale_x_discrete(labels = c(R = "R",
                              J = "J",
                              V = "V")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.38))) +
  labs(x = "Amendment",
       y = "Substrate utilisation (AUC)") +
  theme_fig() +
  theme(axis.text.x = element_text(angle = 0,
                                   hjust = 0.5,
                                   size = 9),
        axis.text.y = element_text(size = 8),
        axis.title = element_text(size = 11),
        strip.text = element_text(size = 9),
        # Legend is extracted and positioned separately
        legend.position = "none",
        panel.grid = element_blank())

# -----------------------------------------------------------------------------
# S9. Create the two supplementary legends
# -----------------------------------------------------------------------------
# Construct an independent legend source.
# This provides:
#   Soil history: coloured points
#   Substrate group: coloured squares

history_legend_data <- data.frame(
  Soiltype = factor(names(soil_colors),
                    levels = names(soil_colors)))

group_legend_data <- data.frame(
  Substrate_group = factor(names(group_colours),
                           levels = names(group_colours)))

legend_source <- ggplot() +
  # Soil history legend
  geom_point(data = history_legend_data,
             aes(x = 1,
                 y = 1,
                 colour = Soiltype),
             shape = 16,
             size = 3) +
  # Substrate-group legend
  geom_point(data = group_legend_data,
             aes(x = 1,
                 y = 1,
                 fill = Substrate_group),
             shape = 22,
             size = 4,
             colour = "grey30") +
  scale_colour_manual(values = soil_colors,
                      labels = soil_names,
                      name = "Soil history") +
  scale_fill_manual(values = group_colours,
                    breaks = names(group_colours),
                    name = "Substrate group") +
  guides(
    colour = guide_legend(order = 1,
                          override.aes = list(size = 3.5)),
    fill = guide_legend(order = 2,
                        override.aes = list(shape = 22, size = 4, colour = "grey30"))) +
  theme_void() +
  theme(legend.position       = "right",
        legend.box            = "vertical",
        legend.box.just       = "left",
        legend.title          = element_text(size = 13, face = "plain"),
        legend.text           = element_text(size = 11),
        legend.spacing.y      = grid::unit(5, "mm"),
        legend.key.size       = grid::unit(5, "mm"),
        legend.background     = element_blank(),
        legend.box.background = element_blank())

# Extract both legends as a single vertically arranged grob.
shared_sub_legend <- cowplot::get_legend(legend_source)

stopifnot(!is.null(shared_sub_legend))

# -----------------------------------------------------------------------------
# S10. Combine supplementary figure and legends
# -----------------------------------------------------------------------------
# Legends occupy the upper part of the right-hand column.
# The remaining space is left empty to keep both legends near the top.

legend_column <- (patchwork::wrap_elements(full = shared_sub_legend) /
                    patchwork::plot_spacer()) +
  plot_layout(heights = c(1, 2))

# Main plot takes most of the width;
# both legends appear in the right-hand column.
fig_sub <- (p_sub + theme(legend.position = "none")) | legend_column

fig_sub <- fig_sub +
  plot_layout(widths = c(5, 1.2))

# -----------------------------------------------------------------------------
# S11. Save supplementary figure

save_fig(fig_sub, "Figure_S_EcoPlate_individual_substrates.png",20, 22)
print(fig_sub)
