############################################################
# FIGURE 5: EcoPlate substrate preferences and PCA
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(vegan)
  library(cowplot)
  library(tibble)
})

set.seed(123)
dir.create("Figures", recursive = TRUE, showWarnings = FALSE)
dir.create("Tables",  recursive = TRUE, showWarnings = FALSE)

# ---- 0. Settings ------------------------------------------------------------

od_path <- "data/ecoplate.csv"

if (!file.exists(od_path)) {
  stop("Missing required input: ", od_path)
}

group_order <- c("C_R", "C_J", "C_V",
                 "N_R", "N_J", "N_V",
                 "O_R", "O_J", "O_V")

soil_levels <- c("C", "N", "O")

# Panel A amendment order must follow the new order within each soil history
amendment_levels_panel_a <- c("R", "J", "V")

# Panel B kept identical to before
amendment_levels_panel_b <- c("R", "J", "V")

soil_colours <- c(C = "#F8766D",
                  N = "#00BA38",
                  O = "#619CFF")

amendment_shapes <- c(J = 16,
                      R = 17,
                      V = 15)

substrate_colours <- c("Amines"                      = "red",
                       "Amino acids"                 = "#2A6EBB",
                       "Carbohydrates"               = "#F0AB00",
                       "Carboxylic and acetic acids" = "#C50086",
                       "Polymers"                    = "#7D5CC6",
                       "Phenolic compounds"          = "#E37222")

# PCA arrow scaling
pca_arrow_fraction     <- 0.9
pca_label_gap_fraction <- 0.07

auc_start <- 0
auc_end   <- 8

# ---- 1. Helper functions ----------------------------------------------------

normalise_substrate <- function(x) {
  trimws(gsub("[[:space:]]+", " ", as.character(x)))
}

trapezoid_auc <- function(time, response) {
  ord <- order(time)
  time <- time[ord]
  response <- response[ord]
  
  if (length(time) < 2L ||
      any(!is.finite(time)) ||
      any(!is.finite(response)) ||
      any(diff(time) <= 0)) {
    stop("AUC requires >=2 unique ordered time points with finite values.")
  }
  
  sum(diff(time) * (head(response, -1L) + tail(response, -1L)) / 2)
}

mean_ci_95 <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  
  if (n == 0L) {
    return(data.frame(
      n = 0,
      mean = NA_real_,
      sd = NA_real_,
      se = NA_real_,
      ci_lower = NA_real_,
      ci_upper = NA_real_
    ))
  }
  
  m  <- mean(x)
  sd <- if (n > 1L) stats::sd(x) else 0
  se <- sd / sqrt(n)
  tcrit <- if (n > 1L) stats::qt(0.975, df = n - 1) else NA_real_
  
  ci_lower <- if (n > 1L) m - tcrit * se else m
  ci_upper <- if (n > 1L) m + tcrit * se else m
  
  data.frame(n = n,
             mean = m,
             sd = sd,
             se = se,
             ci_lower = ci_lower,
             ci_upper = ci_upper)
}

# ---- 2. Read and validate EcoPlate OD data ----------------------------------

od <- read.csv(od_path, check.names = FALSE, stringsAsFactors = FALSE)

required_od <- c("Days", "OD", "Treatment", "Replicate",
                 "Substrate", "Group", "Code")

if (!all(required_od %in% names(od))) {
  stop(
    "OD file missing columns: ",
    paste(setdiff(required_od, names(od)), collapse = ", ")
  )
}

od <- od %>%
  dplyr::transmute(
    Days            = as.numeric(Days),
    OD              = as.numeric(OD),
    Treatment_group = trimws(as.character(Treatment)),
    EcoReplicate    = suppressWarnings(as.integer(as.character(Replicate))),
    Substrate       = normalise_substrate(Substrate),
    Substrate_group = trimws(as.character(Group)),
    Code            = trimws(as.character(Code))
  ) %>%
  dplyr::mutate(
    Soiltype  = sub("_.*$", "", Treatment_group),
    Amendment = sub("^.*_", "", Treatment_group),
    Plate_ID  = paste(Treatment_group, EcoReplicate, sep = "_")
  )

if (any(!is.finite(od$Days)) || any(!is.finite(od$OD))) {
  stop("Missing/non-finite OD or time values found.")
}
if (any(od$OD < 0)) {
  stop("Negative corrected OD values found. Review raw data before calculating AUC.")
}
if (!all(od$Treatment_group %in% group_order)) {
  stop("Unexpected treatment groups found in EcoPlate data.")
}
if (!setequal(sort(unique(od$EcoReplicate)), 1:3)) {
  stop("Expected EcoPlate replicates 1, 2 and 3.")
}
if (anyDuplicated(od[c("Plate_ID", "Code", "Days")])) {
  stop("Duplicate measurements found by Plate_ID, substrate and day.")
}
if (any(od$Days < auc_start | od$Days > auc_end)) {
  stop("OD observations outside configured AUC interval.")
}

substrate_info <- od %>%
  dplyr::distinct(Code, Substrate, Substrate_group) %>%
  dplyr::arrange(Substrate_group, Code)

if (anyDuplicated(substrate_info$Code) || anyDuplicated(substrate_info$Substrate)) {
  stop("Substrate labels/codes are not uniquely mapped.")
}
if (!all(substrate_info$Substrate_group %in% names(substrate_colours))) {
  stop(
    "Unrecognised substrate classes: ",
    paste(
      setdiff(unique(substrate_info$Substrate_group), names(substrate_colours)),
      collapse = ", "
    )
  )
}

write.csv(substrate_info, "Tables/Figure_5_substrate_lookup.csv", row.names = FALSE)

plate_info <- od %>%
  dplyr::distinct(Plate_ID, Treatment_group, EcoReplicate, Soiltype, Amendment) %>%
  dplyr::arrange(factor(Treatment_group, levels = group_order), EcoReplicate)

expected_days <- seq(auc_start, auc_end, by = 1)

curve_qc <- od %>%
  dplyr::group_by(Plate_ID, Code) %>%
  dplyr::summarise(n_timepoints = dplyr::n(),
                   timepoints_complete = identical(sort(Days), expected_days),
                   od_range = diff(range(OD)),
                   .groups = "drop")

if (nrow(curve_qc) != nrow(plate_info) * nrow(substrate_info) ||
    !all(curve_qc$timepoints_complete)) {
  write.csv(curve_qc, "Tables/Figure_5_OD_curve_QC.csv", row.names = FALSE)
  stop("Incomplete or irregular time series. See Tables/Figure_5_OD_curve_QC.csv")
}

# ---- 3. Calculate observed AUC per plate x substrate ------------------------

auc_long <- od %>%
  dplyr::group_by(
    Plate_ID, Treatment_group, Soiltype, Amendment,
    EcoReplicate, Substrate_group, Substrate, Code
  ) %>%
  dplyr::summarise(
    AUC = trapezoid_auc(Days, OD),
    max_OD = max(OD),
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    curve_qc %>% dplyr::select(Plate_ID, Code, od_range),
    by = c("Plate_ID", "Code")
  ) %>%
  dplyr::mutate(Constant_curve = od_range == 0)

if (anyNA(auc_long$AUC) || any(auc_long$AUC < 0)) {
  stop("Invalid AUC values detected.")
}

# ---- 4. Plot theme ----------------------------------------------------------

figure_theme <- ggplot2::theme_bw(base_size = 18) +
  ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                 panel.grid.minor = ggplot2::element_blank(),
                 panel.border     = ggplot2::element_rect(
                   colour = "black", fill = NA, linewidth = 0.5),
                 axis.title   = ggplot2::element_text(size = 26, colour = "black"),
                 axis.text    = ggplot2::element_text(size = 18, colour = "black"),
                 strip.text   = ggplot2::element_text(size = 22, colour = "black"),
                 legend.title = ggplot2::element_text(size = 26, colour = "black"),
                 legend.text  = ggplot2::element_text(size = 18, colour = "black"))

# ---- 5. Panel A data: mean AUC and 95% CI -----------------------------------

# Summary within each soil x amendment x substrate
auc_summary <- auc_long %>%
  dplyr::group_by(Soiltype, Amendment, Treatment_group, Substrate_group, Substrate, Code) %>%
  dplyr::group_modify(~ mean_ci_95(.x$AUC)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(Soiltype  = factor(Soiltype,  levels = soil_levels),
                Amendment = factor(Amendment, levels = amendment_levels_panel_a))

write.csv(auc_summary, "Tables/Figure_5A_AUC_summary_95CI.csv", row.names = FALSE)

# Rank substrates WITHIN each soil history using mean AUC across the 3 amendments
substrate_rank <- auc_long %>%
  dplyr::group_by(Soiltype, Substrate_group, Substrate, Code) %>%
  dplyr::summarise(Soil_mean_AUC = mean(AUC, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::group_by(Soiltype) %>%
  dplyr::arrange(dplyr::desc(Soil_mean_AUC), Substrate, .by_group = TRUE) %>%
  dplyr::mutate(Rank = dplyr::row_number(),
                SubstrateRow = paste0(Soiltype, "__", 
                                      sprintf("%02d", 
                                              Rank), 
                                      "__", Substrate)) %>%
  dplyr::ungroup()

write.csv(substrate_rank,"Tables/Figure_5A_substrate_order_by_soil.csv",
  row.names = FALSE)

# Make a factor that gives a DIFFERENT substrate order for each soil history row
row_levels <- substrate_rank %>%
  dplyr::group_by(Soiltype) %>%
  dplyr::arrange(Rank, .by_group = TRUE) %>%
  dplyr::summarise(Levels = list(rev(SubstrateRow)), .groups = "drop") %>%
  dplyr::pull(Levels) %>%
  unlist(use.names = FALSE)

auc_summary <- auc_summary %>%
  dplyr::left_join(substrate_rank %>%
      dplyr::select(Soiltype, Substrate, Substrate_group, Code, Rank, SubstrateRow),
    by = c("Soiltype", "Substrate", "Substrate_group", "Code")) %>%
  dplyr::mutate(SubstrateRow = factor(SubstrateRow, levels = row_levels),
                Soiltype     = factor(Soiltype, levels = soil_levels),
                Amendment    = factor(Amendment, levels = amendment_levels_panel_a))

# Put substrate names on the actual y axis rather than drawing text outside
# the first facet. ggplot will allocate sufficient width to these labels.
# Identifiers remain unique across soil histories, enabling independent
# rankings for each soil row while preserving alignment between amendments.
substrate_label_lookup <- stats::setNames(
  substrate_rank$Substrate, substrate_rank$SubstrateRow
)

# Draw the substrate-class strip immediately INSIDE the left edge of the
# left-most (RDF) facet, adjacent to its y-axis substrate labels.
panel_a_labels <- substrate_rank %>%
  dplyr::mutate(
    Soiltype = factor(Soiltype, levels = soil_levels),
    Amendment = factor("R", levels = amendment_levels_panel_a),
    SubstrateRow = factor(SubstrateRow, levels = row_levels)
  )

# The observed data have been checked for CIs extending below -8. Use
# coord_cartesian rather than scale limits: out-of-range CI lines are clipped
# graphically, never removed from the underlying data or statistics.
x_axis_left <- -8
x_axis_right <- ceiling(max(auc_summary$ci_upper, na.rm = TRUE))
if (x_axis_right <= x_axis_left) stop("Invalid AUC x-axis bounds.")
if (any(auc_summary$ci_lower < x_axis_left)) {
  warning("Some 95% CIs extend below -8 and will be clipped in Panel A.")
}
class_strip_x     <- -7.55
class_strip_width <- 0.7

p_a <- ggplot2::ggplot(auc_summary,
                       ggplot2::aes(y = SubstrateRow)) +
  ggplot2::geom_segment(ggplot2::aes(x = ci_lower, xend = ci_upper,
                                     yend = SubstrateRow),
                        linewidth = 0.43, colour = "grey35") +
  ggplot2::geom_point(ggplot2::aes(x = mean),
                      shape = 21, size = 1.75, stroke = 0.3,
                      fill = "black", colour = "black") +
  ggplot2::geom_tile(data = panel_a_labels,
                     ggplot2::aes(x = class_strip_x, fill = Substrate_group),
                     inherit.aes = TRUE,
                     width = class_strip_width, height = 0.78,
                     colour = "grey85", linewidth = 0.2) +
  ggplot2::facet_grid(Soiltype ~ Amendment,
                      scales = "free_y", space = "free_y",
                      labeller = ggplot2::labeller(
                        Soiltype = c(C = "Conventional", N = "Natural", O = "Organic"),
                        Amendment = c(R = "RDF", J = "Jeevamrit", V = "Vermicompost"))) +
  ggplot2::scale_y_discrete(
    labels = function(x) unname(substrate_label_lookup[as.character(x)]),
    expand = ggplot2::expansion(add = 0.65)) +
  ggplot2::scale_fill_manual(
    values = substrate_colours, breaks = names(substrate_colours),
    name = "Substrate class") +
  ggplot2::scale_x_continuous(
    breaks = seq(-8, x_axis_right, by = 4),
    expand = ggplot2::expansion(mult = 0)) +
  ggplot2::coord_cartesian(xlim = c(x_axis_left, x_axis_right), clip = "on") +
  ggplot2::labs(
    x = expression("Substrate utilisation (AUC, OD"[590] * " × days)"),
    y = NULL) +
  figure_theme +
  ggplot2::theme(axis.text.y = ggplot2::element_text(size = 17, colour = "black",
                                                     margin = ggplot2::margin(r = 5)),
                 axis.ticks.y = ggplot2::element_blank(),
                 legend.position = "bottom",
                 legend.box = "horizontal",
                 legend.direction = "horizontal",
                 panel.spacing.x = grid::unit(0.14, "in"),
                 panel.spacing.y = grid::unit(0.08, "in"),
                 plot.margin = ggplot2::margin(t = 8, r = 6, b = 8, l = 6),
                 strip.text = ggplot2::element_text(size = 20)) +
  ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1,
                                               title.position = "top",
                                               title.hjust = 0,
                                               override.aes = list(colour = "grey80", 
                                                                   linewidth = 0.2)))

# ---- 6. Prepare matrix for Panel B ------------------------------------------

auc_wide <- auc_long %>%
  dplyr::select(Plate_ID, Code, AUC) %>%
  tidyr::pivot_wider(names_from = Code, values_from = AUC)

auc_matrix <- as.matrix(auc_wide[, substrate_info$Code, drop = FALSE])
rownames(auc_matrix) <- auc_wide$Plate_ID
storage.mode(auc_matrix) <- "double"

if (any(!is.finite(auc_matrix))) {
  stop("AUC matrix incomplete; do not impute missing values.")
}
if (any(rowSums(auc_matrix) <= 0)) {
  stop("At least one EcoPlate has zero total AUC.")
}

# Relative AUC profile per plate, then Hellinger transform
auc_relative   <- sweep(auc_matrix, 1, rowSums(auc_matrix), "/")
auc_hellinger  <- sqrt(auc_relative)

write.csv(
  as.data.frame(auc_hellinger) %>% tibble::rownames_to_column("Plate_ID"),
  "Tables/Figure_5B_plate_hellinger_profiles.csv",
  row.names = FALSE
)

# ---- 7. Panel B: PCA of Hellinger-transformed AUC profiles ------------------

pca <- prcomp(auc_hellinger, center = TRUE, scale. = FALSE)
percent <- 100 * pca$sdev^2 / sum(pca$sdev^2)

scores <- as.data.frame(pca$x[, 1:2, drop = FALSE]) %>%
  tibble::rownames_to_column("Plate_ID") %>%
  dplyr::left_join(plate_info, by = "Plate_ID") %>%
  dplyr::mutate(
    Soiltype = factor(Soiltype, levels = soil_levels),
    Amendment = factor(Amendment, levels = amendment_levels_panel_b)
  )

loading_tbl <- as.data.frame(pca$rotation[, 1:2, drop = FALSE]) %>%
  tibble::rownames_to_column("Code") %>%
  dplyr::left_join(
    substrate_info %>% dplyr::select(Code, Substrate_group),
    by = "Code"
  )

if (anyNA(loading_tbl$Substrate_group)) {
  stop("Missing PCA substrate-group mapping.")
}

class_loadings <- loading_tbl %>%
  dplyr::group_by(Substrate_group) %>%
  dplyr::summarise(
    PC1 = mean(PC1),
    PC2 = mean(PC2),
    n_substrates = dplyr::n(),
    .groups = "drop"
  )

score_extent <- max(abs(c(scores$PC1, scores$PC2)))
loading_extent <- max(sqrt(class_loadings$PC1^2 + class_loadings$PC2^2))

if (!is.finite(loading_extent) || loading_extent <= 0) {
  stop("Cannot compute PCA loading arrows.")
}

class_arrow_multiplier <- pca_arrow_fraction * score_extent / loading_extent
label_gap <- pca_label_gap_fraction * score_extent

class_loadings <- class_loadings %>%
  dplyr::mutate(
    xend = PC1 * class_arrow_multiplier,
    yend = PC2 * class_arrow_multiplier,
    arrow_length = sqrt(xend^2 + yend^2),
    unit_x = dplyr::if_else(arrow_length > 0, xend / arrow_length, 0),
    unit_y = dplyr::if_else(arrow_length > 0, yend / arrow_length, 0),
    label_x = xend + label_gap * unit_x,
    label_y = yend + label_gap * unit_y,
    label_hjust = dplyr::case_when(
      unit_x >  0.25 ~ 0,
      unit_x < -0.25 ~ 1,
      TRUE ~ 0.5
    ),
    label_vjust = dplyr::case_when(
      abs(unit_x) <= 0.25 & unit_y > 0 ~ 0,
      abs(unit_x) <= 0.25 & unit_y < 0 ~ 1,
      TRUE ~ 0.5
    ),
    Substrate_group_label = dplyr::if_else(
      Substrate_group == "Carboxylic and acetic acids",
      "Carboxylic &\nacetic acids",
      Substrate_group
    )
  )

p_b <- ggplot(scores, ggplot2::aes(PC1, PC2, colour = Soiltype, shape = Amendment)) +
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey75") +
  ggplot2::geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey75") +
  ggplot2::geom_point(size = 4) +
  ggplot2::geom_segment(
    data = class_loadings,
    ggplot2::aes(x = 0, y = 0, xend = xend, yend = yend),
    inherit.aes = FALSE,
    colour = "black",
    linewidth = 0.4,
    arrow = grid::arrow(length = grid::unit(0.25, "cm"))
  ) +
  ggplot2::geom_text(
    data = class_loadings,
    mapping = ggplot2::aes(
      x = label_x,
      y = label_y,
      label = Substrate_group_label,
      hjust = label_hjust,
      vjust = label_vjust
    ),
    inherit.aes = FALSE,
    colour = "black",
    size = 6,
    show.legend = FALSE
  ) +
  ggplot2::scale_colour_manual(
    values = soil_colours,
    breaks = soil_levels,
    labels = c(
      C = "Conventional",
      N = "Natural",
      O = "Organic"
    )
  ) +
  ggplot2::scale_shape_manual(
    values = amendment_shapes,
    breaks = amendment_levels_panel_b,
    labels = c(
      J = "Jeevamrit",
      R = "RDF",
      V = "Vermicompost"
    )
  ) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(
    x = sprintf("PC1 (%.1f%%)", percent[1]),
    y = sprintf("PC2 (%.1f%%)", percent[2]),
    colour = "Soil Type",
    shape = "Treatment"
  ) +
  figure_theme +
  ggplot2::theme(
    legend.position = "right",
    legend.spacing.x = grid::unit(0.6, "cm"),
    legend.margin = ggplot2::margin(t = 0, b = 0)
  )

# Optional multivariate summary retained from the earlier workflow
profile_dist <- stats::dist(auc_hellinger, method = "euclidean")
profile_meta <- plate_info[match(rownames(auc_hellinger), plate_info$Plate_ID), ]
stopifnot(identical(profile_meta$Plate_ID, rownames(auc_hellinger)))

profile_meta$Soiltype  <- factor(profile_meta$Soiltype, levels = soil_levels)
profile_meta$Amendment <- factor(profile_meta$Amendment, levels = amendment_levels_panel_b)

profile_perm <- vegan::adonis2(
  profile_dist ~ Soiltype * Amendment,
  data = profile_meta,
  permutations = 9999,
  by = "terms"
)

writeLines(
  c(
    "PERMANOVA: Hellinger-transformed EcoPlate AUC profiles",
    capture.output(profile_perm),
    "",
    "Dispersion by soil history:",
    capture.output(anova(vegan::betadisper(profile_dist, profile_meta$Soiltype))),
    "",
    "Dispersion by amendment:",
    capture.output(anova(vegan::betadisper(profile_dist, profile_meta$Amendment)))
  ),
  "Tables/Figure_5B_AUC_profile_statistics.txt"
)

# ---- 8. Combined Figure 5 -------------------------------------------------
# Full-width top row: PCA (left), PCA key (centre), substrate-class key (right).
# Full-width bottom row: ranked AUC plots with NO repeated legend.
# Draw A and B in the same outer left gutter for exact vertical alignment.

# Both extracted legends use a vertical, single-column layout and top titles.
pca_legend_plot <- p_b +
  ggplot2::guides(
    colour = ggplot2::guide_legend(ncol = 1, title.position = "top", title.hjust = 0),
    shape  = ggplot2::guide_legend(ncol = 1, title.position = "top", title.hjust = 0)
  ) +
  ggplot2::theme(
    legend.position = "right",
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.title = ggplot2::element_text(size = 22, hjust = 0),
    legend.text = ggplot2::element_text(size = 18),
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.box.margin = ggplot2::margin(0, 0, 0, 0)
  )
pca_legend <- cowplot::get_legend(pca_legend_plot)
if (is.null(pca_legend)) stop("Unable to extract PCA legend.")

substrate_legend_plot <- p_a +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      ncol = 1, title.position = "top", title.hjust = 0,
      override.aes = list(colour = "grey80", linewidth = 0.2)
    )
  ) +
  ggplot2::theme(
    legend.position = "right",
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.title = ggplot2::element_text(size = 22, hjust = 0),
    legend.text = ggplot2::element_text(size = 18),
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.box.margin = ggplot2::margin(0, 0, 0, 0)
  )
substrate_legend <- cowplot::get_legend(substrate_legend_plot)
if (is.null(substrate_legend)) stop("Unable to extract substrate-class legend.")

# No fixed aspect ratio: this frees the PCA to use the available top-row width.
pca_panel <- p_b +
  ggplot2::theme(
    legend.position = "none",
    plot.margin = ggplot2::margin(15, 25, 10, 12)
  )

auc_panel <- p_a +
  ggplot2::theme(
    legend.position = "none",
    plot.margin = ggplot2::margin(t = 8, r = 12, b = 8, l = 8)
  )

# Coordinates are fractions of the FULL figure width, not nested columns.
# Adjust these four settings to fine-tune widths and horizontal positions.
pca_x                <- 0.035
pca_width            <- 0.51
pca_legend_x         <- 0.55
substrate_legend_x   <- 0.765

# Identical panel-tag x positions in the two rows ensure that A and B align.
panel_tag_x <- 0.008

# Separate legend columns are drawn side-by-side at the top right.
top_row <- cowplot::ggdraw() +
  cowplot::draw_plot(pca_panel,
                     x = pca_x, y = 0.06, width = pca_width, height = 0.90) +
  cowplot::draw_grob(pca_legend,
                     x = pca_legend_x, y = 0.14, width = 0.20, height = 0.73) +
  cowplot::draw_grob(substrate_legend,
                     x = substrate_legend_x, y = 0.14, width = 0.23, height = 0.73) +
  cowplot::draw_label("A", x = panel_tag_x, y = 0.98,
                      hjust = 0, vjust = 1, size = 30, fontface = "bold")

bottom_row <- cowplot::ggdraw() +
  cowplot::draw_plot(auc_panel,
                     x = 0.015, y = 0, width = 0.985, height = 1) +
  cowplot::draw_label("B", x = panel_tag_x, y = 0.995,
                      hjust = 0, vjust = 1, size = 30, fontface = "bold")

# Retain ample vertical space for three sets of 31 ranked substrates.
combined <- cowplot::plot_grid(
  top_row, bottom_row,
  ncol = 1, rel_heights = c(5.7, 20.3)
)

# ---- 9. Export -------------------------------------------------------------
ggplot2::ggsave(
  "Figures/5a_EcoPlate_PCA.png",
  pca_panel, width = 10, height = 7, units = "in",
  dpi = 400, limitsize = FALSE, bg = "white"
)

ggplot2::ggsave(
  "Figures/5b_substrate_preferences.png",
  auc_panel, width = 20, height = 20.3, units = "in",
  dpi = 400, limitsize = FALSE, bg = "white"
)

ggplot2::ggsave(
  "Figures/Figure_5.png",
  combined, width = 20, height = 26, units = "in",
  dpi = 400, limitsize = FALSE, bg = "white"
)

print(combined)
