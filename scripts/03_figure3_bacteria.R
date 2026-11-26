# -----------------------------------------------------------------------------
# FIGURE 3 | Bacterial community composition
# -----------------------------------------------------------------------------

source('scripts/00_common.R')
library(ggdendro)

m <- read_meta()
b <- read_bacteria(m)

class_palette <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E",
                   "#E6AB02", "#A6761D", "#1F78B4", "#B2DF8A", "#FB9A99",
                   "#6A3D9A", "#FF7F00", "#33A02C", "#E31A1C", "#A6CEE3",
                   "#B15928", "#CAB2D6", "#FDBF6F", "#8DD3C7", "#FFFFB3",
                   "#BEBADA", "#FB8072", "#80B1D3", "#FDB462", "#B3DE69",
                   "#FCCDE5", "#BC80BD", "#CCEBC5", "#FFED6F", "#4D4D4D")

# -----------------------------------------------------------------------------
# PCoA and PERMANOVA

names_genus <- as.character(b$tax$Genus)
names_genus[is.na(names_genus) | !nzchar(names_genus)] <- 'Unclassified'


# Calculate alpha diversity early so Figure 2 can access the exported sample
# means and ANOVA even if a later Figure 3 visualisation fails.
message('Figure 3: calculating bacterial alpha diversity (100 rarefactions)...')

# -----------------------------------------------------------------------------
# Supplementary figure | Repeated-rarefaction bacterial alpha diversity
# -----------------------------------------------------------------------------
# Rarefy ASV counts before aggregating to genus. This preserves the sampling
# process while ensuring that Observed refers to genera, not ASVs.
# Each biological sample contributes ONE averaged value to the ANOVA;
# rarefaction iterations are not independent biological replicates.

n_rarefactions <- 100L
alpha_metrics  <- c('Observed', 'Shannon', 'Pielou')
metric_labels  <- c(Observed = 'Observed genera',
                    Shannon = 'Shannon diversity',
                    Pielou = "Pielou's evenness")

# Rows: samples; columns: ASVs. Follow the metadata order used for Figure 3.
asv_counts <- t(b$counts)
stopifnot(identical(rownames(asv_counts), as.character(b$meta$Code)),
          ncol(asv_counts) == length(names_genus),
          all(is.finite(asv_counts)), all(asv_counts >= 0),
          all(asv_counts == floor(asv_counts)))

read_depth <- rowSums(asv_counts)
stopifnot(all(read_depth > 0))
rarefaction_depth <- as.integer(min(read_depth))
cat('Rarefaction depth:', rarefaction_depth, 'reads; iterations:',
    n_rarefactions, '\n')

set.seed(123)
alpha_iterations <- vector('list', n_rarefactions)

for (i in seq_len(n_rarefactions)) {
  rare_asv <- vegan::rrarefy(asv_counts, sample = rarefaction_depth)
  stopifnot(all(rowSums(rare_asv) == rarefaction_depth))

  # Pool ASVs assigned to the same genus, retaining unclassified taxa as one
  # operational genus category, consistently with the main Figure 3 analysis.
  rare_genus <- t(rowsum(t(rare_asv), group = names_genus, reorder = FALSE))
  observed <- vegan::specnumber(rare_genus)
  shannon  <- vegan::diversity(rare_genus, index = 'shannon')

  alpha_iterations[[i]] <- data.frame(
    Code = rownames(rare_genus),
    Iteration = i,
    Observed = as.numeric(observed),
    Shannon = as.numeric(shannon),
    Pielou = ifelse(observed > 1, shannon / log(observed), NA_real_)
  )
}

alpha_all <- dplyr::bind_rows(alpha_iterations)
write_tbl(alpha_all, 'Figure_S_Bacterial_alpha_diversity_iterations.csv')

# Average over rarefactions for each biological sample.
alpha_avg <- alpha_all %>%
  group_by(Code) %>%
  summarise(across(all_of(alpha_metrics), ~ mean(.x, na.rm = TRUE)),
            .groups = 'drop') %>%
  mutate(Original_reads = unname(read_depth[Code]),
         Rarefied_reads = rarefaction_depth)

alpha <- b$meta %>%
  left_join(alpha_avg, by = 'Code')
stopifnot(nrow(alpha) == nrow(b$meta),
          !anyNA(alpha[, alpha_metrics]),
          !anyDuplicated(alpha$Code),
          all(table(alpha$Group) > 0))
write_tbl(alpha, 'Figure_S_Bacterial_alpha_diversity_samples.csv')

# Summary statistics are calculated across biological samples, not rarefactions.
alpha_summary <- alpha %>%
  group_by(Soiltype, Treatment, Group) %>%
  summarise(n = n(),
            across(all_of(alpha_metrics),
                   list(mean = ~ mean(.x), se = ~ sd(.x) / sqrt(length(.x))),
                   .names = '{.col}_{.fn}'),
            .groups = 'drop')
write_tbl(alpha_summary, 'Figure_S_Bacterial_alpha_diversity_summary.csv')

# Two-way factorial ANOVAs, matching the experimental model elsewhere.
alpha_anova <- dplyr::bind_rows(lapply(alpha_metrics, function(metric) {
  d <- alpha
  d$Y <- d[[metric]]
  z <- as.data.frame(anova(lm(Y ~ Soiltype * Treatment, data = d)))
  z$Term <- rownames(z)
  z %>%
    filter(Term != 'Residuals') %>%
    transmute(Metric = metric, Effect = Term, df = Df,
              F = `F value`, p = `Pr(>F)`)
}))
write_tbl(alpha_anova, 'Figure_S_Bacterial_alpha_diversity_ANOVA.csv')

# Tukey-adjusted comparisons among all nine combinations, as in the original
# alpha-diversity analysis. No compact letter display is added to the figure.
alpha_pairwise <- dplyr::bind_rows(lapply(alpha_metrics, function(metric) {
  d <- alpha
  d$Y <- d[[metric]]
  mod <- lm(Y ~ Group, data = d)
  as.data.frame(pairs(emmeans::emmeans(mod, ~ Group),
                              adjust = 'tukey')) %>%
    mutate(Metric = metric, .before = 1)
}))
write_tbl(alpha_pairwise, 'Figure_S_Bacterial_alpha_diversity_Tukey.csv')

# Supplementary boxplots show individual sample averages. All metrics share
# soil-history colours and amendment shapes with the main bacterial figure.
alpha_plot <- alpha %>%
  pivot_longer(cols = all_of(alpha_metrics),
               names_to = 'Metric', values_to = 'Value') %>%
  mutate(Metric = factor(Metric, levels = alpha_metrics,
                         labels = unname(metric_labels[alpha_metrics])))

p_alpha <- ggplot(alpha_plot,
                  aes(x = Treatment, y = Value, fill = Soiltype)) +
  geom_boxplot(position = position_dodge(width = 0.75), width = 0.65,
               alpha = 0.6, outlier.shape = NA) +
  geom_point(aes(shape = Treatment, group = Soiltype),
             position = position_jitterdodge(jitter.width = 0.12,
                                             jitter.height = 0,
                                             dodge.width = 0.75, seed = 123),
             size = 2.8, colour = 'black', alpha = 0.9) +
  facet_wrap(~ Metric, scales = 'free_y', nrow = 1) +
  scale_fill_manual(values = soil_colors, labels = soil_names,
                    name = 'Soil history') +
  scale_shape_manual(values = amend_shapes, labels = amend_names,
                     name = 'Amendment') +
  labs(x = 'Amendment', y = 'Alpha diversity') +
  theme_fig() +
  theme(axis.title   = element_text(size = 26),
        axis.text    = element_text(size = 20),
        legend.text  = element_text(size = 20),
        legend.title = element_text(size = 23),
        axis.text.x  = element_text(angle = 0, hjust = 0.5),
        legend.position = 'right',
        strip.text   = element_text(size = 22)) +
  guides(fill = guide_legend(override.aes = list(shape = NA)))

save_fig(p_alpha, 'Figure_S_Bacterial_alpha_diversity.png', 18, 7)
print(p_alpha)

gc  <- rowsum(b$counts, names_genus)
rel <- t(gc)
rel <- sweep(rel, 1, rowSums(rel), '/')

d    <- vegdist(rel, 'bray')
perm <- fit_permanova(d, b$meta, 'Genus community', 9999)

write_tbl(as.data.frame(perm$raw) %>% tibble::rownames_to_column('Term'),
          'Figure_3_PERMANOVA.csv')

# Pairwise PERMANOVA on the SAME genus-level Bray-Curtis dissimilarities
# used for the omnibus model. Each test compares two levels of one factor,
# pooling over levels of the other factor (appropriate for this balanced
# design, noting that these are not within-soil amendment comparisons).
# BH adjustment is applied to the three tests within each factor.
# These p-values are exploratory post hoc tests, not a test of interactions.
pairwise_permanova <- function(dist_obj, metadata, factor_name,
                               nperm = 9999L) {
  stopifnot(factor_name %in% names(metadata),
            inherits(dist_obj, 'dist'),
            attr(dist_obj, 'Size') == nrow(metadata))

  # The distance object and metadata must have the same sample order.
  sample_ids <- attr(dist_obj, 'Labels')
  stopifnot(!is.null(sample_ids),
            identical(sample_ids, as.character(metadata$Code)))

  lev <- levels(droplevels(factor(metadata[[factor_name]])))
  comparisons <- combn(lev, 2L, simplify = FALSE)

  result <- dplyr::bind_rows(lapply(comparisons, function(pair) {
    keep <- !is.na(metadata[[factor_name]]) &
      as.character(metadata[[factor_name]]) %in% pair
    submeta <- droplevels(metadata[keep, , drop = FALSE])
    subdist <- stats::as.dist(as.matrix(dist_obj)[keep, keep, drop = FALSE])
    submeta$Pair_group <- factor(as.character(submeta[[factor_name]]),
                                 levels = pair)

    # Reproducible Monte Carlo permutations using the shared seed in 00_common.R.
    fit <- vegan::adonis2(subdist ~ Pair_group, data = submeta,
                         permutations = nperm, by = 'terms')
    # With by = 'terms', the tested factor is explicitly named Pair_group.
    stopifnot('Pair_group' %in% rownames(fit),
              all(is.finite(unlist(fit['Pair_group',
                c('Df', 'F', 'R2', 'Pr(>F)')]))))
    data.frame(
      Factor = factor_name,
      Level_1 = pair[1],
      Level_2 = pair[2],
      Contrast = paste(pair, collapse = ' vs '),
      n_1 = sum(submeta$Pair_group == pair[1]),
      n_2 = sum(submeta$Pair_group == pair[2]),
      Df = as.numeric(fit['Pair_group', 'Df']),
      Residual_df = as.numeric(fit['Residual', 'Df']),
      F = as.numeric(fit['Pair_group', 'F']),
      R2 = as.numeric(fit['Pair_group', 'R2']),
      p = as.numeric(fit['Pair_group', 'Pr(>F)']),
      Permutations = nperm
    )
  }))
  stopifnot(nrow(result) == 3L,
            all(is.finite(result$F)),
            all(is.finite(result$R2)),
            all(is.finite(result$p)))
  result$p_BH <- p.adjust(result$p, method = 'BH')
  result
}

set.seed(123)
pairwise_history <- pairwise_permanova(d, b$meta, 'Soiltype')
pairwise_amendment <- pairwise_permanova(d, b$meta, 'Treatment')
pairwise_results <- dplyr::bind_rows(pairwise_history, pairwise_amendment)

write_tbl(pairwise_results, 'Figure_3_pairwise_PERMANOVA_BH.csv')
cat('\nPairwise genus-level Bray-Curtis PERMANOVA (BH within factor):\n')
print(pairwise_results, row.names = FALSE)

write_tbl(data.frame(Factor = c('Soiltype', 'Treatment'),
                     p = c(
      permutest(betadisper(d, b$meta$Soiltype),  permutations = 9999)$tab[1, 'Pr(>F)'],
      permutest(betadisper(d, b$meta$Treatment), permutations = 9999)$tab[1, 'Pr(>F)'])),
      'Figure_3_PERMDISP.csv')

pco <- cmdscale(d, k = 2, eig = TRUE, add = TRUE)

scores <- data.frame(PC1  = pco$points[, 1],
                     PC2  = pco$points[, 2],
                     Code = rownames(pco$points)) %>%
  left_join(m, by = 'Code')

varp <- 100 * pco$eig[1:2] / sum(pco$eig[pco$eig > 0])
ps   <- perm$table

# -----------------------------------------------------------------------------
# Consistent figure formatting

base_font_size    <- 27
axis_title_size   <- 33
axis_text_size    <- 27
legend_text_size  <- 29
legend_title_size <- 31
panel_tag_size    <- 40

# Shared theme across all panels
theme_common <- theme(
  text         = element_text(size = base_font_size),
  axis.title   = element_text(size = axis_title_size, colour = "black"),
  axis.text    = element_text(size = axis_text_size, colour = "black"),
  legend.title = element_text(size = legend_title_size),
  legend.text  = element_text(size = legend_text_size),
  plot.tag     = element_text(size = panel_tag_size, face = "plain"),
  panel.grid   = element_blank())

# -----------------------------------------------------------------------------
# Panel A: PCoA

annot <- paste0('PERMANOVA\n',
                '        History: R² = ', sprintf('%.3f', ps$eta2[1]),
                ', p = ', format.pval(ps$p[1], digits = 2),
                '\nAmendment: R² = ', sprintf('%.3f', ps$eta2[2]),
                ', p = ', format.pval(ps$p[2], digits = 2),
                '\n  Interaction: R² = ', sprintf('%.3f', ps$eta2[3]),
                ', p = ', format.pval(ps$p[3], digits = 2))

# Axis ranges and additional annotation space
x_rng <- range(scores$PC1, na.rm = TRUE)
y_rng <- range(scores$PC2, na.rm = TRUE)

x_span <- diff(x_rng)
y_span <- diff(y_rng)

# Extra space to the left and above the observations
x_pad_left  <- 0.20 * x_span
x_pad_right <- 0.05 * x_span
y_pad_top   <- 0.48 * y_span
y_pad_bottom <- 0.08 * y_span

x_limits <- c(x_rng[1] - x_pad_left,
              x_rng[2] + x_pad_right)

y_limits <- c(y_rng[1] - y_pad_bottom,
              y_rng[2] + y_pad_top)

# Position annotation in the added space
annot_x <- x_limits[1] + 0.02 * diff(x_limits)
annot_y <- y_limits[2] - 0.02 * diff(y_limits)

p1 <- ggplot(scores,
             aes(PC1, PC2, colour = Soiltype, shape = Treatment)) +
  geom_hline(yintercept = 0, linetype = 2, colour = 'grey75', alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = 2, colour = 'grey75', alpha = 0.7) +
  geom_point(size = 5.5, alpha = 0.85) +
  annotate('text',
           x = annot_x,
           y = annot_y,
           label = annot,
           hjust = 0,
           vjust = 1,
           size = 5.0) +
  scale_colour_manual(values = soil_colors,
                      labels = soil_names,
                      name = 'Soil history') +
  scale_shape_manual(values = amend_shapes,
                     labels = amend_names,
                     name = 'Amendment') +
  guides(colour = guide_legend(order = 1),
         shape  = guide_legend(order = 2)) +
  labs(x = sprintf('PCoA1 (%.1f%%)', varp[1]),
       y = sprintf('PCoA2 (%.1f%%)', varp[2])) +
  coord_equal(xlim = x_limits,
              ylim = y_limits,
              clip = 'off') +
  theme_fig() +
  theme_common +
  theme(plot.margin = margin(10, 10, 10, 15))

p1

# -----------------------------------------------------------------------------
# UPGMA dendrogram and stacked class bars

cl <- as.character(b$tax$Class)
cl[is.na(cl) | !nzchar(cl)] <- 'Unclassified'

class_counts <- rowsum(b$counts, cl)

class_rel <- sweep(
  class_counts,
  2,
  colSums(class_counts),
  '/'
) * 100

means <- sapply(groups, function(g)
  rowMeans(
    class_rel[
      , b$meta$Code[b$meta$Group == g],
      drop = FALSE
    ]
  )
)

hc <- hclust(
  vegdist(t(means), 'bray'),
  method = 'average'
)

dd <- ggdendro::dendro_data(as.dendrogram(hc))

ord <- ggdendro::label(dd)$label[
  order(ggdendro::label(dd)$x)
]

top <- names(
  sort(rowMeans(means), decreasing = TRUE)
)[1:min(20, nrow(means))]

# -----------------------------------------------------------------------------
# Exploratory class-level differential relative-abundance analyses
# -----------------------------------------------------------------------------
# Analyse the 20 classes actually shown individually in Figure 3B.
# The "Others" category is descriptive and is not tested separately.
# Keep the original relative abundances for the stacked bars; use CLR for ANOVA.
# Adding 0.5 to every class count avoids log(0). CLR is calculated relative
# to ALL classified/unclassified class categories, not just the plotted top 20.
# Hence effects concern class abundance relative to the community as a whole,
# not changes in absolute bacterial abundance.

stopifnot(identical(colnames(class_counts), as.character(b$meta$Code)),
          all(is.finite(class_counts)), all(class_counts >= 0),
          length(top) == 20L, !anyDuplicated(top))

class_log <- log(class_counts + 0.5)
class_clr <- sweep(class_log, 2, colMeans(class_log), FUN = '-')

# Sample-level table (one observation per biological replicate).
class_anova_samples <- as.data.frame(t(class_clr[top, , drop = FALSE])) %>%
  tibble::rownames_to_column('Code') %>%
  tidyr::pivot_longer(-Code, names_to = 'Class', values_to = 'CLR') %>%
  dplyr::left_join(
    b$meta %>% dplyr::select(Code, Soiltype, Treatment, Group),
    by = 'Code'
  ) %>%
  dplyr::mutate(
    Class = factor(Class, levels = top),
    Relative_abundance_percent = as.numeric(
      class_rel[cbind(match(as.character(Class), rownames(class_rel)),
                      match(Code, colnames(class_rel)))]
    )
  )

stopifnot(nrow(class_anova_samples) == length(top) * nrow(b$meta),
          !anyNA(class_anova_samples[, c('CLR', 'Soiltype', 'Treatment',
                                         'Relative_abundance_percent')]))
write_tbl(class_anova_samples, 'Figure_3_class_ANOVA_sample_values.csv')

# Two-way ANOVA for each displayed class; effect sizes are eta-squared
# calculated using the total sum of squares (including residuals).
# Evaluate residual normality and group variance homogeneity as diagnostics.
class_anova <- dplyr::bind_rows(lapply(top, function(taxon) {
  dat <- as.data.frame(dplyr::filter(class_anova_samples,
                                    as.character(Class) == taxon))
  mod <- stats::lm(CLR ~ Soiltype * Treatment, data = dat)
  tab <- as.data.frame(stats::anova(mod))
  tab$Effect <- rownames(tab)
  total_ss <- sum(tab[['Sum Sq']])
  stopifnot(is.finite(total_ss), total_ss > 0)

  shapiro_p <- stats::shapiro.test(stats::residuals(mod))$p.value
  levene_p <- as.numeric(car::leveneTest(CLR ~ Group, data = dat,
                                         center = median)[1, 'Pr(>F)'])

  tab %>%
    dplyr::filter(Effect != 'Residuals') %>%
    dplyr::transmute(
      Class = taxon,
      Effect = Effect,
      df = Df,
      Residual_df = stats::df.residual(mod),
      F = `F value`,
      p = `Pr(>F)`,
      eta2 = `Sum Sq` / total_ss,
      Shapiro_p = shapiro_p,
      Levene_p = levene_p
    )
})) %>%
  dplyr::group_by(Effect) %>%
  dplyr::mutate(p_BH = stats::p.adjust(p, method = 'BH')) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(Class = factor(Class, levels = top)) %>%
  dplyr::arrange(Class, match(Effect,
                               c('Soiltype', 'Treatment', 'Soiltype:Treatment')))

stopifnot(nrow(class_anova) == 3L * length(top))
write_tbl(class_anova, 'Figure_3_class_two_way_ANOVA_CLR_BH.csv')

# Untransformed means for interpretation; statistical tests use CLR values.
class_anova_summary <- class_anova_samples %>%
  dplyr::group_by(Class, Soiltype, Treatment, Group) %>%
  dplyr::summarise(
    n = dplyr::n(),
    Mean_percent = mean(Relative_abundance_percent),
    SD_percent = stats::sd(Relative_abundance_percent),
    SE_percent = SD_percent / sqrt(n),
    Mean_CLR = mean(CLR),
    .groups = 'drop'
  )
write_tbl(class_anova_summary, 'Figure_3_class_ANOVA_descriptive.csv')


# -----------------------------------------------------------------------------
# Post hoc class-level comparisons: soil history and amendment
# -----------------------------------------------------------------------------
# Use the SAME factorial CLR model as the omnibus class ANOVA.
# Compare marginal means of all three histories and all three amendments.
# Tukey adjustment is applied to the three pairs within each class and factor.
# A further BH correction across the 60 Tukey-adjusted p-values within each
# factor (20 classes x 3 comparisons) controls cross-class multiplicity.
# Only export comparisons as significant when the corresponding omnibus
# class-level effect also passes BH adjustment at p < 0.05.
# No within-cell simple effects are tested because the interaction was not
# significant for any of the displayed classes after BH correction.

class_pairwise_all <- dplyr::bind_rows(lapply(top, function(taxon) {
  dat <- as.data.frame(dplyr::filter(
    class_anova_samples, as.character(Class) == taxon
  ))
  mod <- stats::lm(CLR ~ Soiltype * Treatment, data = dat)

  dplyr::bind_rows(lapply(c('Soiltype', 'Treatment'), function(term) {
    # Named marginal means are averaged equally over the other factor,
    # appropriate for the balanced 3 x 3 design.
    emm <- suppressMessages(emmeans::emmeans(mod, specs = term))
    pairs_out <- emmeans::contrast(emm, method = 'pairwise', adjust = 'tukey')
    res <- as.data.frame(summary(pairs_out, infer = c(TRUE, TRUE),
                                 adjust = 'tukey'))

    # Convert "C - N" / "R - J" into explicit group labels.
    levels_pair <- strsplit(as.character(res$contrast), ' - ', fixed = TRUE)
    level_1 <- vapply(levels_pair, `[`, character(1), 1L)
    level_2 <- vapply(levels_pair, `[`, character(1), 2L)

    # Percentages are descriptive only; model estimates are on the CLR scale.
    marginal_percent <- tapply(dat$Relative_abundance_percent,
                               dat[[term]], mean)

    data.frame(
      Class = taxon,
      Effect = term,
      Contrast = as.character(res$contrast),
      Level_1 = level_1,
      Level_2 = level_2,
      Mean_percent_1 = unname(marginal_percent[level_1]),
      Mean_percent_2 = unname(marginal_percent[level_2]),
      Difference_percent_descriptive = unname(marginal_percent[level_1] -
                                                marginal_percent[level_2]),
      Estimate_CLR = res$estimate,
      SE = res$SE,
      df = res$df,
      Lower95_CLR = res$lower.CL,
      Upper95_CLR = res$upper.CL,
      t_ratio = res$t.ratio,
      p_Tukey = res$p.value
    )
  }))
})) %>%
  dplyr::group_by(Effect) %>%
  dplyr::mutate(p_Tukey_BH = stats::p.adjust(p_Tukey, method = 'BH')) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(
    class_anova %>%
      dplyr::transmute(Class = as.character(Class), Effect,
                       Omnibus_p_BH = p_BH),
    by = c('Class', 'Effect')
  ) %>%
  dplyr::mutate(
    Significant = !is.na(Omnibus_p_BH) & Omnibus_p_BH < 0.05 &
      p_Tukey_BH < 0.05,
    # Positive CLR contrast means higher abundance RELATIVE to the
    # community geometric mean in Level_1, not absolute enrichment.
    Higher_CLR = dplyr::if_else(Estimate_CLR >= 0, Level_1, Level_2)
  ) %>%
  dplyr::arrange(Effect, Class, p_Tukey_BH)

stopifnot(nrow(class_pairwise_all) == length(top) * 2L * 3L,
          all(is.finite(class_pairwise_all$p_Tukey)),
          all(is.finite(class_pairwise_all$p_Tukey_BH)))

# Export all tests for transparency and significant tests for interpretation.
write_tbl(class_pairwise_all,
          'Figure_3_class_pairwise_Tukey_BH_all.csv')
class_pairwise_significant <- class_pairwise_all %>%
  dplyr::filter(Significant)
write_tbl(class_pairwise_significant,
          'Figure_3_class_pairwise_Tukey_BH_significant.csv')

cat('\nSignificant class-level pairwise comparisons',
    '(Tukey, BH across classes, omnibus BH significant):\n')
print(class_pairwise_significant, row.names = FALSE)
cat('\nNumbers of significant pairwise comparisons by factor:\n')
print(class_pairwise_all %>%
        dplyr::group_by(Effect) %>%
        dplyr::summarise(n_significant = sum(Significant), .groups = 'drop'))

cat('\nTop 20 class-level factorial ANOVAs (CLR; BH-adjusted within term):\n')
print(class_anova, row.names = FALSE)
cat('\nNumber of classes with BH-adjusted p < 0.05 by model term:\n')
print(class_anova %>%
        dplyr::group_by(Effect) %>%
        dplyr::summarise(Significant_classes = sum(p_BH < 0.05),
                         .groups = 'drop'))
cat('\nClasses with Shapiro or Levene p < 0.05 require diagnostic review:\n')
print(class_anova %>%
        dplyr::filter(Shapiro_p < 0.05 | Levene_p < 0.05) %>%
        dplyr::distinct(Class, Shapiro_p, Levene_p), row.names = FALSE)

other <- colSums(
  means[
    setdiff(rownames(means), top),
    ,
    drop = FALSE
  ]
)

wide <- rbind(means[top, , drop = FALSE], Others = other)

long <- as.data.frame(wide) %>%
  tibble::rownames_to_column('Class') %>%
  pivot_longer(-Class,
               names_to = 'Group',
               values_to = 'Percent') %>%
  mutate(x = match(Group, ord),
         Class = factor(Class,
                        levels = rev(c(top, 'Others'))))

# Class colour palette
pal <- setNames(class_palette[seq_along(top)], top)
pal <- c(pal, Others = '#BDBDBD')

# -----------------------------------------------------------------------------
# Panel B: Dendrogram

pd <- ggplot(ggdendro::segment(dd)) +
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 0.65) +
  scale_x_continuous(limits = c(0.5, 9.5), expand = c(0, 0)) +
  labs(y = 'Bray-Curtis',
       x = NULL) +
  theme_fig() +
  theme_common +
  theme(panel.border = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank(),
        axis.line.y = element_line(colour = 'black', linewidth = 0.5),
        plot.margin = margin(5, 5, 0, 5))

pd

# -----------------------------------------------------------------------------
# Panel C: Stacked bar chart

pb <- ggplot(long,
             aes(x, Percent, fill = Class)) +
  geom_col(width = 0.85, colour = 'grey25', linewidth = 0.1) +
  scale_x_continuous(breaks = 1:9,
                     labels = ord,
                     limits = c(0.5, 9.5),
                     expand = c(0, 0)) +
  scale_fill_manual(values = pal,
                    breaks = c(top, 'Others')) +
  labs(y = 'Mean relative abundance (%)',
       x = 'Soil history × Amendment') +
  theme_fig() +
  theme_common +
  theme(panel.border = element_blank(),
        axis.line  = element_line(colour = 'black', linewidth = 0.5),
        axis.ticks = element_line(colour = 'black', linewidth = 0.5),
        axis.text.x = element_text(size = axis_text_size, angle = 45,
                                   hjust = 1, colour = 'black'),
        plot.margin = margin(0, 5, 5, 5)) +
  guides(fill = guide_legend(ncol = 1, reverse = TRUE))

pb

# -----------------------------------------------------------------------------
# Environmental associations | community ordination and individual genera
# -----------------------------------------------------------------------------
# Three distinct analyses are exported:
# (1) envfit: associations of soil variables with the first TWO PCoA axes.
#     envfit r2 is NOT whole-community explained variance or causation.
# (2) Partial (conditional) PERMANOVA: additional Bray-Curtis variation
#     associated with each variable after Soiltype * Treatment.
# (3) Genus-level CLR linear regressions: conditional genus--environment
#     associations controlling for soil history and amendment.
# BH correction applies within the 12 envfit tests, the 12 conditional
# PERMANOVA tests, and across ALL genus x environment regressions.
# Each analysis uses the same 36 biological samples as Figure 3A.

assoc_env_vars <- c('SOC', 'TotalN', 'NitrateN', 'AmmoniaN', 'AP',
                    'pH', 'EC', 'Phosphatase', 'Urease',
                    'Dehydrogenase', 'ORP', 'Fe')
assoc_env_labels <- c(
  SOC = 'SOC', TotalN = 'Extractable total N', NitrateN = 'Nitrate N',
  AmmoniaN = 'Ammonium N', AP = 'Available P', pH = 'pH',
  EC = 'Electrical conductivity', Phosphatase = 'Phosphatase',
  Urease = 'Urease', Dehydrogenase = 'Dehydrogenase',
  ORP = 'ORP', Fe = 'Fe'
)
# Log1p reduces leverage from high positive observations. pH and ORP remain
# on their measured scales. All resulting variables are standardised (z).
assoc_log1p_vars <- c('SOC', 'TotalN', 'NitrateN', 'AmmoniaN',
                      'AP', 'EC', 'Phosphatase', 'Urease',
                      'Dehydrogenase', 'Fe')
assoc_min_prevalence <- 0.20  # proportion of samples where genus is present
assoc_pseudocount <- 0.5     # reads added to every genus before CLR
assoc_nperm <- 9999L

stopifnot(all(assoc_env_vars %in% names(b$meta)),
          identical(rownames(rel), as.character(b$meta$Code)),
          identical(colnames(gc), as.character(b$meta$Code)),
          identical(rownames(pco$points), as.character(b$meta$Code)))

assoc_meta <- b$meta
for (v in assoc_env_vars) {
  x <- as.numeric(assoc_meta[[v]])
  if (any(!is.finite(x))) stop('Missing/non-finite environmental values: ', v)
  if (v %in% assoc_log1p_vars) {
    if (any(x < 0)) stop('Negative values prevent log1p for: ', v)
    x <- log1p(x)
  }
  if (!is.finite(stats::sd(x)) || stats::sd(x) == 0) {
    stop('Environmental variable has no variation: ', v)
  }
  assoc_meta[[paste0('Env_', v)]] <- as.numeric(scale(x))
}

# ----- Community-level associations: envfit on two-dimensional PCoA -----------
# These are vector fits, not constrained ordination and not species loadings.
assoc_vectors <- as.matrix(assoc_meta[, paste0('Env_', assoc_env_vars),
                                      drop = FALSE])
colnames(assoc_vectors) <- assoc_env_vars
set.seed(123)
assoc_envfit <- vegan::envfit(pco$points[, 1:2, drop = FALSE],
                              assoc_vectors, permutations = assoc_nperm)
assoc_envfit_table <- data.frame(
  Variable = assoc_env_vars,
  Label = unname(assoc_env_labels[assoc_env_vars]),
  Axis1_direction = assoc_envfit$vectors$arrows[assoc_env_vars, 1],
  Axis2_direction = assoc_envfit$vectors$arrows[assoc_env_vars, 2],
  r2_two_axis = unname(assoc_envfit$vectors$r[assoc_env_vars]),
  p = unname(assoc_envfit$vectors$pvals[assoc_env_vars]),
  Permutations = assoc_nperm,
  row.names = NULL
) %>%
  dplyr::mutate(p_BH = stats::p.adjust(p, method = 'BH'),
                Significant_BH = p_BH < 0.05) %>%
  dplyr::arrange(p_BH, dplyr::desc(r2_two_axis))
write_tbl(assoc_envfit_table, 'Figure_3_environment_envfit_PCoA.csv')

# ----- Conditional community-level tests on the full Bray-Curtis matrix ------
# Each environmental predictor is entered AFTER Soiltype * Treatment,
# providing its incremental (sequential) R2 conditional on the experiment.
# Run predictors separately to avoid collinearity among all 12 soil variables.
assoc_partial_permanova <- dplyr::bind_rows(lapply(assoc_env_vars, function(v) {
  dat <- assoc_meta
  dat$Env_value <- dat[[paste0('Env_', v)]]
  set.seed(123)
  a <- vegan::adonis2(d ~ Soiltype * Treatment + Env_value,
                       data = dat, permutations = assoc_nperm, by = 'terms')
  stopifnot('Env_value' %in% rownames(a))
  data.frame(Variable = v,
             Incremental_R2 = as.numeric(a['Env_value', 'R2']),
             F = as.numeric(a['Env_value', 'F']),
             df = as.numeric(a['Env_value', 'Df']),
             Residual_df = as.numeric(a['Residual', 'Df']),
             p = as.numeric(a['Env_value', 'Pr(>F)']),
             Permutations = assoc_nperm)
})) %>%
  dplyr::mutate(p_BH = stats::p.adjust(p, method = 'BH'),
                Significant_BH = p_BH < 0.05) %>%
  dplyr::arrange(p_BH, dplyr::desc(Incremental_R2))
write_tbl(assoc_partial_permanova,
          'Figure_3_environment_conditional_PERMANOVA.csv')

# ----- Individual genus associations: CLR response and adjusted regressions ----
# Genus prevalence is calculated from the untransformed sample counts.
# Retain all original genus categories in the CLR denominator, including
# those not individually tested. The pooled 'Unclassified' genus is excluded
# from genus-specific claims because it represents multiple distinct lineages.
assoc_prev <- rowMeans(gc > 0)
assoc_genera <- names(assoc_prev)[assoc_prev >= assoc_min_prevalence]
assoc_genera <- setdiff(assoc_genera, 'Unclassified')
if (!length(assoc_genera)) stop('No genera pass prevalence filter')

assoc_log <- log(gc + assoc_pseudocount)
assoc_clr <- sweep(assoc_log, 2L, colMeans(assoc_log), FUN = '-')
stopifnot(identical(colnames(assoc_clr), as.character(assoc_meta$Code)))

assoc_genus_table <- dplyr::bind_rows(lapply(assoc_genera, function(g) {
  dat <- assoc_meta
  dat$Genus_CLR <- as.numeric(assoc_clr[g, ])
  dplyr::bind_rows(lapply(assoc_env_vars, function(v) {
    dat$Env_value <- dat[[paste0('Env_', v)]]
    # This additive design estimates conditional (within-design) association;
    # it does not test whether an environmental association differs by group.
    fit <- stats::lm(Genus_CLR ~ Soiltype + Treatment + Env_value, data = dat)
    cf <- summary(fit)$coefficients['Env_value', , drop = FALSE]
    ci <- stats::confint(fit, parm = 'Env_value', level = 0.95)
    data.frame(
      Genus = g, Variable = v,
      Prevalence = unname(assoc_prev[g]),
      Mean_relative_abundance_percent = mean(rel[, g]) * 100,
      n = nrow(dat),
      Beta_CLR_per_SD = unname(cf[1, 'Estimate']),
      SE = unname(cf[1, 'Std. Error']),
      t = unname(cf[1, 't value']),
      df = stats::df.residual(fit),
      p = unname(cf[1, 'Pr(>|t|)']),
      Lower95 = unname(ci[1]), Upper95 = unname(ci[2]),
      Shapiro_p = stats::shapiro.test(stats::residuals(fit))$p.value,
      stringsAsFactors = FALSE
    )
  }))
})) %>%
  dplyr::mutate(
    p_BH = stats::p.adjust(p, method = 'BH'),
    Significant_BH = p_BH < 0.05,
    Direction = dplyr::if_else(Beta_CLR_per_SD > 0, 'Positive', 'Negative'),
    Environmental_transform = dplyr::if_else(
      Variable %in% assoc_log1p_vars, 'log1p, then z-score', 'z-score')
  ) %>%
  dplyr::arrange(p_BH, Genus, Variable)
stopifnot(nrow(assoc_genus_table) == length(assoc_genera) * length(assoc_env_vars),
          all(is.finite(assoc_genus_table$p_BH)))
write_tbl(assoc_genus_table,
          'Figure_3_genus_environment_associations_all.csv')

assoc_genus_significant <- assoc_genus_table %>%
  dplyr::filter(Significant_BH) %>%
  dplyr::arrange(p_BH, dplyr::desc(abs(Beta_CLR_per_SD)))
write_tbl(assoc_genus_significant,
          'Figure_3_genus_environment_associations_significant.csv')

# ----- Exploratory unadjusted associations for comparison ----------------------
# This provides a direct comparison with the adjusted models above. Unadjusted
# associations may reflect soil history or amendment, not independent gradients.
# BH is applied over the same genus x variable testing family in both analyses.
assoc_genus_unadjusted <- dplyr::bind_rows(lapply(assoc_genera, function(g) {
  dat <- assoc_meta
  dat$Genus_CLR <- as.numeric(assoc_clr[g, ])
  dplyr::bind_rows(lapply(assoc_env_vars, function(v) {
    dat$Env_value <- dat[[paste0('Env_', v)]]
    fit <- stats::lm(Genus_CLR ~ Env_value, data = dat)
    cf <- summary(fit)$coefficients['Env_value', , drop = FALSE]
    data.frame(Genus = g, Variable = v,
               Beta_unadjusted = as.numeric(cf[1, 'Estimate']),
               p_unadjusted = as.numeric(cf[1, 'Pr(>|t|)']))
  }))
})) %>%
  dplyr::mutate(p_unadjusted_BH = stats::p.adjust(p_unadjusted, method = 'BH'),
                Significant_unadjusted_BH = p_unadjusted_BH < 0.05)
write_tbl(assoc_genus_unadjusted,
          'Figure_3_genus_environment_associations_unadjusted.csv')

assoc_genus_adjustment_comparison <- assoc_genus_unadjusted %>%
  dplyr::left_join(
    assoc_genus_table %>%
      dplyr::select(Genus, Variable, Beta_CLR_per_SD, p_BH, Significant_BH),
    by = c('Genus', 'Variable')
  ) %>%
  dplyr::mutate(
    Association_pattern = dplyr::case_when(
      Significant_unadjusted_BH & Significant_BH ~ 'Significant in both',
      Significant_unadjusted_BH & !Significant_BH ~ 'Unadjusted only',
      !Significant_unadjusted_BH & Significant_BH ~ 'Adjusted only',
      TRUE ~ 'Not significant in either'
    )
  )
write_tbl(assoc_genus_adjustment_comparison,
          'Figure_3_genus_environment_adjustment_comparison.csv')


cat('\nEnvironmental vector fit to PCoA (r2 for two axes):\n')
print(assoc_envfit_table, row.names = FALSE)
cat('\nConditional Bray-Curtis PERMANOVA for environmental variables:\n')
print(assoc_partial_permanova, row.names = FALSE)
cat('\nGenus/environment tests:', nrow(assoc_genus_table),
    '; significant after global BH:', nrow(assoc_genus_significant), '\n')

# ----- Heatmap of significant, adjusted genus--environment associations --------
# Show up to 25 genera, ranked by smallest BH-adjusted p-value; full tables
# retain every tested association. All 12 environmental properties are shown.
assoc_heat_genera <- assoc_genus_significant %>%
  dplyr::group_by(Genus) %>%
  dplyr::summarise(best_p = min(p_BH), .groups = 'drop') %>%
  dplyr::arrange(best_p) %>%
  dplyr::slice_head(n = 25L) %>%
  dplyr::pull(Genus)

if (length(assoc_heat_genera)) {
  assoc_heat <- assoc_genus_table %>%
    dplyr::filter(Genus %in% assoc_heat_genera) %>%
    dplyr::mutate(
      Genus = factor(Genus, levels = rev(assoc_heat_genera)),
      Variable = factor(Variable, levels = assoc_env_vars),
      Star = dplyr::if_else(Significant_BH, '*', '')
    )
  # Colour represents conditional CLR regression coefficient per 1 SD of the
  # environmental predictor; star denotes BH-significant associations.
  lim <- max(abs(assoc_heat$Beta_CLR_per_SD))
  p_assoc_heat <- ggplot(assoc_heat,
                         aes(Variable, Genus, fill = Beta_CLR_per_SD)) +
    geom_tile(colour = 'white', linewidth = 0.2) +
    geom_text(aes(label = Star), size = 4, fontface = 'bold') +
    scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B',
                         midpoint = 0, limits = c(-lim, lim),
                         name = 'CLR coefficient\n(per 1 SD)') +
    scale_x_discrete(labels = assoc_env_labels) +
    labs(x = NULL, y = NULL,
         title = 'Bacterial genus–environment associations',
         subtitle = 'Adjusted for soil history and amendment; * BH-adjusted p < 0.05') +
    theme_minimal(base_size = 14) +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 50, hjust = 1),
          axis.text.y = element_text(face = 'italic'),
          plot.title = element_text(face = 'bold'))
  save_fig(p_assoc_heat, 'Figure_S_genus_environment_heatmap.png', 16, 11)
  write_tbl(assoc_heat %>% dplyr::mutate(Genus = as.character(Genus),
                                         Variable = as.character(Variable)),
            'Figure_3_genus_environment_heatmap_values.csv')
  print(p_assoc_heat)
} else {
  message('No genus–environment associations survive BH correction; ',
          'the significant-results CSV is empty and no significance heatmap ',
          'is generated. See the complete associations table.')
}

# ----- Add significant environmental gradients and influential taxa to 2A ---
# IMPORTANT: This is the ONLY Figure 3 PCoA; no separate 3C or 3D is made.
# Only BH-significant environmental variables are plotted as arrows. These
# arrows summarise correlations with PCoA1 and PCoA2 (not causal effects).
# For genera, fit CLR-transformed genus profiles to the SAME two-axis PCoA and
# rank by fitted r2. These are ordination associations, NOT variance-contribution
# estimates or constrained-ordination loadings. Apply BH across all eligible
# genera before selecting up to eight, to avoid uncorrected post hoc labels.
# A separate symbol/colour differentiates genus arrows from soil vectors.

assoc_n_genera_on_pcoa     <- 5L
assoc_env_arrow_fraction   <- 0.55
assoc_genus_arrow_fraction <- 0.31

set.seed(123)
assoc_genus_envfit <- vegan::envfit(pco$points[, 1:2, drop = FALSE],
                                    t(assoc_clr[assoc_genera, , drop = FALSE]),
                                    permutations = assoc_nperm)

assoc_genus_pcoa_fit <- data.frame(
  Genus           = assoc_genera,
  Axis1_direction = as.numeric(assoc_genus_envfit$vectors$arrows[assoc_genera, 1]),
  Axis2_direction = as.numeric(assoc_genus_envfit$vectors$arrows[assoc_genera, 2]),
  r2_two_axis     = as.numeric(assoc_genus_envfit$vectors$r[assoc_genera]),
  p               = as.numeric(assoc_genus_envfit$vectors$pvals[assoc_genera]),
  Permutations    = assoc_nperm,
  stringsAsFactors = FALSE) %>%
  dplyr::mutate(
    p_BH = stats::p.adjust(p, method = 'BH'),
    Significant_BH = p_BH < 0.05,
    Prevalence = as.numeric(assoc_prev[Genus]),
    Mean_relative_abundance_percent = vapply(
      Genus, function(g) mean(rel[, g]) * 100, numeric(1))) %>%
  dplyr::arrange(dplyr::desc(r2_two_axis))

write_tbl(assoc_genus_pcoa_fit, 'Figure_3_genus_PCoA_axis_associations_all.csv')

assoc_top_genera <- assoc_genus_pcoa_fit %>%
  dplyr::filter(Significant_BH) %>%
  dplyr::slice_head(n = assoc_n_genera_on_pcoa)
write_tbl(assoc_top_genera, 'Figure_3_genus_PCoA_top_genus_vectors.csv')

# Give plotted vectors a length on the same coordinate system as the data.
# Fitted strength is encoded by sqrt(r2); arrow-length scaling is for display.
# Both sets of arrows start at the PCoA origin, and are separately styled.
assoc_env_arrows <- assoc_envfit_table %>%
  dplyr::filter(Significant_BH)

assoc_scale_arrows <- function(df, fraction) {
  if (!nrow(df)) return(df)
  df <- df %>%
    dplyr::mutate(
      end_x = Axis1_direction * sqrt(r2_two_axis),
      end_y = Axis2_direction * sqrt(r2_two_axis)
    )
  x_span <- diff(range(scores$PC1))
  y_span <- diff(range(scores$PC2))
  sx <- if (max(abs(df$end_x)) > 0) x_span / max(abs(df$end_x)) else Inf
  sy <- if (max(abs(df$end_y)) > 0) y_span / max(abs(df$end_y)) else Inf
  k <- fraction * min(sx, sy)
  df %>% dplyr::mutate(end_x = end_x * k, end_y = end_y * k)
}

assoc_env_arrows <- assoc_scale_arrows(assoc_env_arrows,
                                      assoc_env_arrow_fraction)
assoc_genus_arrows <- assoc_scale_arrows(assoc_top_genera,
                                        assoc_genus_arrow_fraction)

message('Figure 3A overlays: ', nrow(assoc_env_arrows),
        ' BH-significant environmental vectors and ',
        nrow(assoc_genus_arrows), ' genus vectors.')
if (!nrow(assoc_env_arrows)) {
  warning('No BH-significant environmental gradients to draw on Figure 3A')
}
if (!nrow(assoc_genus_arrows)) {
  warning('No BH-significant genus vectors to draw on Figure 3A')
}

if (nrow(assoc_env_arrows)) {
  p1 <- p1 +
    ggplot2::geom_segment(
      data = assoc_env_arrows,
      ggplot2::aes(x = 0, y = 0, xend = end_x, yend = end_y),
      inherit.aes = FALSE, colour = '#176B75', linewidth = 1,
      arrow = grid::arrow(length = grid::unit(0.18, 'cm'))
    )
}
if (nrow(assoc_genus_arrows)) {
  p1 <- p1 +
    ggplot2::geom_segment(
      data = assoc_genus_arrows,
      ggplot2::aes(x = 0, y = 0, xend = end_x, yend = end_y),
      inherit.aes = FALSE, colour = '#82368C', linewidth = 0.55,
      linetype = 'dashed',
      arrow = grid::arrow(length = grid::unit(0.12, 'cm'))
    )
}

# Labels are positioned outside vector tips; ggrepel is used if installed.
# Avoid mapping them to the soil-history colour and amendment-shape legends.
if (requireNamespace('ggrepel', quietly = TRUE)) {
  if (nrow(assoc_env_arrows)) {
    p1 <- p1 + ggrepel::geom_text_repel(
      data = assoc_env_arrows,
      ggplot2::aes(x = end_x * 1.1, y = end_y * 1.1, label = Label),
      inherit.aes = FALSE, colour = '#176B75', fontface = 'bold',
      size = 4.5, seed = 123, max.overlaps = Inf,
      min.segment.length = 0, box.padding = 0.25, max.time = 2
    )
  }
  if (nrow(assoc_genus_arrows)) {
    p1 <- p1 + ggrepel::geom_text_repel(
      data = assoc_genus_arrows,
      ggplot2::aes(x = end_x * 1.12, y = end_y * 1.12, label = Genus),
      inherit.aes = FALSE, colour = '#82368C', fontface = 'italic',
      size = 4, seed = 123, max.overlaps = Inf,
      min.segment.length = 0, box.padding = 0.2, max.time = 2
    )
  }
} else {
  if (nrow(assoc_env_arrows)) {
    p1 <- p1 + ggplot2::geom_text(
      data = assoc_env_arrows,
      ggplot2::aes(x = end_x * 1.12, y = end_y * 1.12, label = Label),
      inherit.aes = FALSE, colour = '#176B75', fontface = 'bold',
      size = 4.2, check_overlap = TRUE
    )
  }
  if (nrow(assoc_genus_arrows)) {
    p1 <- p1 + ggplot2::geom_text(
      data = assoc_genus_arrows,
      ggplot2::aes(x = end_x * 1.15, y = end_y * 1.15, label = Genus),
      inherit.aes = FALSE, colour = '#82368C', fontface = 'italic',
      size = 3.5, check_overlap = TRUE
    )
  }
}

# NOTE: p1 is assembled into Figure 3 below. Separate Figure 3C/3D plots
# are intentionally no longer generated. The association heatmap remains a
# standalone supplementary diagnostic with the complete CSV tables.
cat('\nFigure 3A environmental vectors (BH-significant envfit):\n')
print(assoc_env_arrows %>%
        dplyr::select(Variable, r2_two_axis, p_BH), row.names = FALSE)
cat('\nFigure 3A genus vectors (top BH-significant by PCoA r2):\n')
print(assoc_top_genera %>%
        dplyr::select(Genus, r2_two_axis, p_BH), row.names = FALSE)


# -----------------------------------------------------------------------------
# Combine figure
p1 <- p1 + labs(tag = "A")
pd <- pd + labs(tag = "B")

# -----------------------------------------------------------------------------
# Combine figure
# -----------------------------------------------------------------------------
# Combine dendrogram and stacked bar chart
stack <- pd / pb +
  plot_layout(heights = c(0.6, 3.4))

# Combine the two main panels
fig <- (p1 | stack) +
  plot_layout(widths = c(1, 1.2)) &
  theme(plot.tag = element_text(size = panel_tag_size, face = "plain"))

# Save the UPDATED combined Figure 3 with the overlays in Panel A.
# No standalone Figure 3C or 3D image is created.
save_fig(fig, "Figure_3.png", 24, 12)
write_tbl(long, 'Figure_3_class_abundance.csv')
print(fig)

