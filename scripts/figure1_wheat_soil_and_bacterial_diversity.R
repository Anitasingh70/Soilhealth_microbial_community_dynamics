############################################################
# FIGURE 1 | Wheat biomass, bacterial classes and dbRDA
############################################################

# ---- 1. Packages, reproducibility and output ---------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(cowplot)
  library(vegan)
  library(ggdendro)
  library(patchwork)
  library(emmeans)
  library(multcomp)
  library(multcompView)
})

set.seed(123)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)
dir.create("tables",  recursive = TRUE, showWarnings = FALSE)

# ---- 2. Central settings -----------------------------------
soil_levels <- c("C", "N", "O")
amendment_levels <- c("R", "J", "V")
group_order <- c("C_R", "C_J", "C_V", "N_R", "N_J", "N_V",
                 "O_R", "O_J", "O_V")

soil_labels <- c(C = "Conventional", N = "Natural", O = "Organic")
amendment_labels <- c(R = "100% RDF", J = "Jeevamrit", V = "Vermicompost")
soil_colours <- c(C = "#F8766D", N = "#00BA38", O = "#619CFF")
amendment_shapes <- c(R = 17, J = 16, V = 15)

# Use the same meaning for colours/shapes in every microbial and soil ordination.
# Biomass uses fixed shoot/root colours; classes have their own categorical palette.
soil_colours_named <- setNames(unname(soil_colours), unname(soil_labels))
amendment_shapes_named <- setNames(unname(amendment_shapes), unname(amendment_labels))

font_axis_title   <- 26
font_axis_text    <- 18
font_legend       <- 23
font_legend_title <- 27
font_facet        <- 20
font_panel        <- 30

# Standalone plots use a consistent 0.9 mm black panel outline.
# Combined plot has empirically tuned widths to appear equal after scaling.
standalone_border <- 0.9
combined_borders  <- c(A = 0.4, B = 0.6, C = 0.6)

figure_width      <- 26
figure_height     <- 17
left_fraction     <- 0.46
left_top_fraction <- 0.49
canvas_gap        <- 0.012
B_legend_fraction <- 0.30
C_legend_fraction <- 0.28

tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
env_vars <- c("pH", "EC", "ORP", "Fe", "AP", "NitrateN", "AmmoniaN",
              "TotalN", "SOC", "Dehydrogenase", "Phosphatase", "Urease")
alpha_metrics <- c("Observed", "Shannon", "Pielou")
metric_labels <- c(Observed = "Observed Genera", Shannon = "Shannon", Pielou = "Evenness")
n_iter <- 100
n_perm <- 999
env_label_gap_fraction <- 0.04
class_palette <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E",
                   "#E6AB02", "#A6761D", "#1F78B4", "#B2DF8A", "#FB9A99",
                   "#6A3D9A", "#FF7F00", "#33A02C", "#E31A1C", "#A6CEE3",
                   "#B15928", "#CAB2D6", "#FDBF6F", "#8DD3C7", "#FFFFB3",
                   "#BEBADA", "#FB8072", "#80B1D3", "#FDB462", "#B3DE69",
                   "#FCCDE5", "#BC80BD", "#CCEBC5", "#FFED6F", "#4D4D4D")

# ---- 3. Shared plotting style ------------------------------
theme_figure <- theme_classic(base_size = 18) + 
  theme(
  text         = element_text(family = "sans", colour = "black"),
  axis.title   = element_text(size = font_axis_title, colour = "black"),
  axis.text    = element_text(size = font_axis_text, colour = "black"),
  strip.text   = element_text(size = font_facet, colour = "black"),
  legend.title = element_text(size = font_legend_title, colour = "black"),
  legend.text  = element_text(size = font_legend, colour = "black"),
  panel.border = element_rect(colour = "black", fill = NA,
                              linewidth = standalone_border),
  panel.grid   = element_blank(),
  axis.line    = element_blank(),
  axis.ticks   = element_blank(),
  plot.background   = element_rect(fill = "white", colour = NA),
  legend.background = element_rect(fill = "white", colour = NA))

border_theme <- function(linewidth) {
  theme(panel.border = element_rect(colour = "black", fill = NA,
                                    linewidth = linewidth),
        axis.line = element_blank())
}

soil_scale <- function() scale_colour_manual(
  name   = "Soil history", values = soil_colours,
  breaks = soil_levels, labels = unname(soil_labels))
amendment_scale <- function() scale_shape_manual(
  name   = "Amendment", values = amendment_shapes,
  breaks = amendment_levels, labels = unname(amendment_labels))

save_figure <- function(plot, filename, width, height) {
  ggsave(file.path("figures", filename), plot = plot,
         width = width, height = height, units = "in",
         dpi = 600, bg = "white", limitsize = FALSE)
}

# ---- 4. Load and validate datasets -------------------------
meta_raw <- read.csv("data/meta.csv", check.names = FALSE,
                     stringsAsFactors = FALSE)
required_meta <- c("Code", "Soiltype", "Treatment", "Tillers",
                   "Shoot_dry_weight", "Root_dry_weight", env_vars)
stopifnot(all(required_meta %in% names(meta_raw)))
meta_raw$Code <- trimws(as.character(meta_raw$Code))
stopifnot(!anyNA(meta_raw$Code), !anyDuplicated(meta_raw$Code))
meta_raw$Soiltype <- factor(meta_raw$Soiltype, levels = soil_levels)
meta_raw$Treatment <- factor(meta_raw$Treatment, levels = amendment_levels)
stopifnot(!anyNA(meta_raw$Soiltype), !anyNA(meta_raw$Treatment))
meta_raw$Group <- factor(paste(meta_raw$Soiltype, meta_raw$Treatment, sep = "_"),
                         levels = group_order)

# The full-label copy is used only in soil PCA; all other analyses retain codes.
meta_pca <- meta_raw %>% mutate(
  Soiltype = factor(as.character(Soiltype), levels = soil_levels,
                    labels = unname(soil_labels)),
  Treatment = factor(as.character(Treatment), levels = amendment_levels,
                     labels = unname(amendment_labels)))

all_data <- read.csv("data/allthedata_16s.csv", row.names = 1,
                     check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(tax_cols %in% names(all_data)))
tax <- all_data[, tax_cols, drop = FALSE]
asv <- all_data[, !names(all_data) %in% tax_cols, drop = FALSE]
asv[] <- lapply(asv, as.numeric)
stopifnot(!anyNA(asv), all(as.matrix(asv) >= 0),
          all(as.matrix(asv) == floor(as.matrix(asv))))

meta <- meta_raw
rownames(meta) <- meta$Code
stopifnot(setequal(colnames(asv), rownames(meta)))
meta <- meta[colnames(asv), , drop = FALSE]
comm <- t(as.matrix(asv))  # rows = samples, columns = ASVs
stopifnot(all(rowSums(comm) > 0))

# ---- 4a. Figure 1A | Shoot/root dry biomass --------------
summary_meta <- meta_raw %>%
  group_by(Group, .drop = FALSE) %>%
  summarise(ShootMean = mean(Shoot_dry_weight, na.rm = TRUE),
            ShootSE   = sd(Shoot_dry_weight,   na.rm = TRUE) / sqrt(n()),
            RootMean  = mean(Root_dry_weight,  na.rm = TRUE),
            RootSE    = sd(Root_dry_weight,    na.rm = TRUE) / sqrt(n()))
# Plot: Diverging bar plot
#   • Shoot bars go UP (+)
#   • Root bars go DOWN (-)
#   • Jittered raw data shown for both
#   • Error bars shown for both

p_biomass <- ggplot(summary_meta, aes(x = Group)) +
  # --- Shoot dry weight (positive direction) ---
  geom_bar(aes(y = ShootMean), stat = "identity", fill = "#228B22", width = 0.6) +
  geom_errorbar(aes(ymin = ShootMean - ShootSE, ymax = ShootMean + ShootSE),
                width = 0.2, colour = "#004d00") +
  # --- Root dry weight (negative direction) ---
  geom_bar(aes(y = -RootMean), stat = "identity", fill = "#8B4513", width = 0.6) +
  geom_errorbar(aes(ymin = -RootMean - RootSE, ymax = -RootMean + RootSE),
                width = 0.2, colour = "#5C3317") +
  # --- Jittered raw data (Shoot & Root) ---
  geom_jitter(data = meta_raw, aes(x = Group, y = Shoot_dry_weight),
              width = 0.15, colour = "black", alpha = 0.5, size = 1.8) +
  geom_jitter(data = meta_raw, aes(x = Group, y = -Root_dry_weight),
              width = 0.15, colour = "black", alpha = 0.5, size = 1.8) +
  # Zero reference line
  geom_hline(yintercept = 0, colour = "black") +
  # line separating reference treatment combo
  geom_vline(xintercept = 1.5, colour = "darkgrey", linetype='dashed')+
  # --- Labels & theme ---
  labs(y = "",
       x = "Soil history × Amendment") +
  theme_figure +
  # Panels A and B retain their angled treatment-group labels.
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none",
        plot.margin = margin(10, 8, 8, 8)) +
  # --- Axis annotations (vertical labels) ---
  annotate("text",
           x = 0.5,
           y = max(summary_meta$ShootMean) * 0.8,
           label = "Shoot dry\nweight (g)",
           vjust = -0.8, hjust = 0.55,
           colour = "black", size = 9.1, angle = 90) +
  annotate("text",
           x = 0.5,
           y = min(-summary_meta$RootMean) * 1.05,
           label = "Root dry\nweight (g)",
           vjust = -0.8, hjust = 0.35,
           colour = "black", size = 9.1, angle = 90) +
  # Allow annotations outside the plotting area
  coord_cartesian(clip = "off")

save_figure(p_biomass, "1a_Divergence_Shootroot_dryweight.png", 10, 6)

# ---- 4b. Tiller counts (supplementary) --------------------
p_tillers <- ggplot(meta_raw,
                    aes(x = Group, y = Tillers)) +
  geom_boxplot(fill = "grey85",
               colour = "black",
               outlier.shape = NA,
               width = 0.65,
               linewidth = 0.6) +
  geom_jitter(width = 0.15,
              height = 0,
              size = 2.8,
              colour = "black",
              alpha = 0.8) +
  # line separating reference treatment combo
  geom_vline(xintercept = 1.5, colour = "darkgrey", linetype='dashed')+
  labs(x = "Soil history × Amendment",
       y = "Tillers") +
  theme_figure +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none",
        plot.margin = margin(10, 8, 8, 8))

save_figure(p_tillers, "S_Boxplot_Tillers.png", 10, 6)

# ---- 5. Soil physicochemistry and enzyme PCA ------------
soil_props <- meta_pca %>%
  dplyr::select(all_of(env_vars))

pca_res <- prcomp(soil_props,
                  center = TRUE,
                  scale. = TRUE)

# Sample scores
scores <- as.data.frame(pca_res$x) %>%
  bind_cols(meta_pca %>%
              dplyr::select(Code,
                            Soiltype,
                            Treatment))

# Variable loadings
loadings <- as.data.frame(pca_res$rotation) %>%
  tibble::rownames_to_column("Variable")
arrow_factor <- min(diff(range(scores$PC1)) / diff(range(loadings$PC1)),
                    diff(range(scores$PC2)) / diff(range(loadings$PC2))) * 0.7

loadings_scaled <- loadings %>%
  mutate(PC1 = PC1 * arrow_factor,
         PC2 = PC2 * arrow_factor)
variance_explained <- summary(pca_res)$importance[2, ]

p_pca <- ggplot(scores,
                aes(x = PC1,
                    y = PC2,
                    colour = Soiltype,
                    shape = Treatment)) +
  # Faint reference lines at the origin
  geom_hline(yintercept = 0,
             linetype = "dashed",
             colour = "grey75") +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             colour = "grey75") +
  # Sample points
  geom_point(size = 5,
             alpha = 0.85) +
  # Loading arrows
  geom_segment(data = loadings_scaled,
               aes(x = 0,
                   y = 0,
                   xend = PC1,
                   yend = PC2),
               inherit.aes = FALSE,
               arrow = arrow(length = grid::unit(0.25, "cm")),
               colour = "black") +
  # Loading labels
  geom_text_repel(data = loadings_scaled,
                  aes(x = PC1,
                      y = PC2,
                      label = Variable),
                  inherit.aes = FALSE,
                  colour = "black",
                  size = 6,
                  segment.colour = "grey50",
                  box.padding = 0.5,
                  max.overlaps = Inf) +
  # Shared soil history colours and amendment shapes.
  scale_colour_manual(name = "Soil history", values = soil_colours_named,
                      breaks = unname(soil_labels)) +
  scale_shape_manual(name = "Amendment", values = amendment_shapes_named,
                     breaks = unname(amendment_labels)) +
  # Axis labels and legend titles
  labs(x = paste0("PC1 (", round(variance_explained["PC1"] * 100, 1), "%)"),
       y = paste0("PC2 (", round(variance_explained["PC2"] * 100, 1), "%)"),
       colour = "Soil history",
       shape = "Amendment") +
  # Equal axis scaling
  coord_fixed(ratio = 1) +
  # Use the same theme as A and B; PCA axis labels remain horizontal.
  theme_figure +
  theme(plot.title = element_text(hjust = 0.5))
# print(p_pca)

save_figure(p_pca, "S_soil_PCA_biplot.png", 12, 8)

# ---- 6. Repeated-rarefaction alpha diversity -------------
read_depth <- rowSums(comm)
min_depth <- min(read_depth)
cat('Original sequencing depths:\n'); print(summary(read_depth))
cat('Rarefaction depth:',min_depth,'reads\n')
alpha_iterations <- vector('list',n_iter)
for (i in seq_len(n_iter)) {
  comm_rare <- vegan::rrarefy(comm,sample=min_depth)
  stopifnot(all(rowSums(comm_rare)==min_depth))
  observed <- vegan::specnumber(comm_rare)
  shannon <- vegan::diversity(comm_rare,index='shannon')
  alpha_iterations[[i]] <- data.frame(
    SampleID=rownames(comm_rare), Iteration=i, Observed=observed,
    Shannon=shannon,
    Simpson=vegan::diversity(comm_rare,index='simpson'),
    InvSimpson=vegan::diversity(comm_rare,index='invsimpson'),
    Pielou=ifelse(observed>1,shannon/log(observed),NA_real_),
    row.names=NULL)
}

alpha_all <- dplyr::bind_rows(alpha_iterations) # Rarefaction warning may occur for very rare ASVs.
alpha_df  <- alpha_all %>% group_by(SampleID) %>%
  summarise(across(all_of(alpha_metrics),~mean(.x,na.rm=TRUE)),.groups='drop')
alpha_df$Original_reads <- read_depth[alpha_df$SampleID]
alpha_df$Rarefied_reads <- min_depth
alpha <- meta %>% tibble::rownames_to_column('SampleID') %>%
  left_join(alpha_df,by='SampleID')
stopifnot(nrow(alpha)==nrow(comm),!anyNA(alpha$Observed),!anyNA(alpha$Shannon))
write.csv(alpha_all,'tables/alpha_diversity_100_iterations.csv',row.names=FALSE)
write.csv(alpha,'tables/alpha_diversity_indices.csv',row.names=FALSE)

# Preserve original intermediate summaries (not exported by source scripts).
alpha_rarefaction_sd <- alpha_all %>% group_by(SampleID) %>%
  summarise(across(all_of(alpha_metrics),
                   list(SD=~sd(.x,na.rm=TRUE),
                        SE=~sd(.x,na.rm=TRUE)/sqrt(sum(!is.na(.x)))),
                   .names='{.col}_{.fn}'),.groups='drop')
se <- function(x) {
  x <- x[!is.na(x)]
  if (length(x)<2) return(NA_real_)
  sd(x)/sqrt(length(x))
}

alpha_summary <- alpha %>% group_by(Soiltype,Treatment) %>%
  summarise(n=n(),across(all_of(alpha_metrics),
           list(mean=~mean(.x,na.rm=TRUE),se=~se(.x)),
           .names='{.col}_{.fn}'),.groups='drop')
alpha_long <- alpha %>%
  pivot_longer(cols=all_of(alpha_metrics),names_to='Metric',values_to='Value')
anova_results <- alpha_long %>% group_by(Metric) %>%
  group_modify(~{
    model <- aov(Value ~ Soiltype*Treatment,data=.x)
    result <- as.data.frame(summary(model)[[1]])
    result$Effect <- trimws(rownames(result))
    result %>% filter(Effect!='Residuals') %>%
      transmute(Effect,Df,F_value=`F value`,p_value=`Pr(>F)`)
  }) %>% ungroup()
write.csv(anova_results,'tables/alpha_diversity_ANOVA.csv',row.names=FALSE)

# Nine-group Tukey comparisons and compact letter displays.
alpha <- alpha %>% mutate(Group=factor(paste(Soiltype,Treatment,sep="_"),levels=group_order))
pairwise_results <- list()
letter_results <- lapply(alpha_metrics,function(metric) {
  model <- lm(reformulate('Group',response=metric),data=alpha)
  emm <- emmeans::emmeans(model,~Group)
  pairwise_results[[metric]] <<- as.data.frame(pairs(emm,adjust='tukey')) %>%
    mutate(Metric=metric)
  cld_result <- multcomp::cld(emm,alpha=0.05,Letters=letters,sort=FALSE)
  as.data.frame(cld_result) %>% mutate(
    Metric=metric,Letter=gsub('\\s+','',.group),
    Soiltype=sub('_.*','',as.character(Group)),
    Treatment=sub('.*_','',as.character(Group))) %>%
    dplyr::select(Metric,Soiltype,Treatment,Letter)
}) %>% dplyr::bind_rows() %>%
  mutate(Soiltype=factor(Soiltype,levels=soil_levels),
         Treatment=factor(Treatment,levels=amendment_levels))
write.csv(letter_results,'tables/alpha_pairwise_letters.csv',row.names=FALSE)
write.csv(dplyr::bind_rows(pairwise_results),
          'tables/alpha_pairwise_comparisons.csv',row.names=FALSE)

# Inferential results are exported; compact letters are not drawn on the plot.
alpha_plot <- alpha %>% pivot_longer(cols=all_of(alpha_metrics),
  names_to='Metric',values_to='Value') %>%
  mutate(Metric=factor(Metric,levels=alpha_metrics,
                       labels=unname(metric_labels[alpha_metrics])))
p_box <- ggplot(alpha_plot,aes(x=Treatment,y=Value,fill=Soiltype)) +
  geom_boxplot(position=position_dodge(width=0.75),width=0.65,
               outlier.shape=NA,alpha=0.6) +
  geom_point(aes(shape=Treatment,group=Soiltype),
             position=position_jitterdodge(jitter.width=0.12,jitter.height=0,
                                          dodge.width=0.75,seed=123),
             size=2.8,alpha=0.9,colour='black') +
  facet_wrap(~Metric,scales='free_y',nrow=1) +
  scale_fill_manual(name='Soil history',values=soil_colours,
                    breaks=soil_levels,labels=unname(soil_labels)) +
  amendment_scale() +
  labs(x='Amendment',y='Alpha diversity') +
  theme_figure +
  theme(axis.text.x=element_text(angle=0,hjust=0.5),
        legend.position='right') +
  guides(fill=guide_legend(override.aes=list(shape=NA,colour=NA)))
save_figure(p_box, "S_AlphaDiversity_Boxplot.png", 16, 6)

# ---- 7. Figure 1B | Bacteria class profiles and UPGMA clustering ----
tax_class <- trimws(as.character(tax$Class))
tax_class[is.na(tax_class) | tax_class==''] <- 'Unclassified'

class_counts <- rowsum(as.matrix(asv),group=tax_class,reorder=FALSE)
sample_depth <- colSums(class_counts)
stopifnot(all(sample_depth>0))

class_rel <- sweep(class_counts,2,sample_depth,'/')*100
stopifnot(all(abs(colSums(class_rel)-100)<1e-6))
write.csv(class_rel,'tables/1b_Class_Relative_Abundance_Samples.csv')

group_means <- sapply(group_order,function(g) {
  samples <- rownames(meta)[meta$Group==g]
  if (!length(samples)) stop('No samples in group: ',g)
  rowMeans(class_rel[,samples,drop=FALSE])
})

group_means <- as.matrix(group_means)
stopifnot(all(abs(colSums(group_means)-100)<1e-6))
write.csv(group_means,'tables/1b_Class_Relative_Abundance_GroupMean.csv')

bc_dist <- vegan::vegdist(t(group_means),method='bray')
write.csv(as.matrix(bc_dist),'tables/1b_BrayCurtis_GroupMean.csv')

hc         <- hclust(bc_dist,method='average')
ddata      <- ggdendro::dendro_data(as.dendrogram(hc),type='rectangle')
dend_order <- ggdendro::label(ddata) %>% dplyr::arrange(x) %>% dplyr::pull(label)
stopifnot(setequal(dend_order, group_order))  # Natural UPGMA order, not experimental order

top30 <- names(sort(rowMeans(group_means),decreasing=TRUE))[
  seq_len(min(30,nrow(group_means)))]
others_sum <- colSums(group_means[setdiff(rownames(group_means),top30),,
                                   drop=FALSE])
top30_df <- rbind(group_means[top30,,drop=FALSE],Others=others_sum)
bar_df <- top30_df %>% as.data.frame() %>%
  tibble::rownames_to_column('Class') %>%
  pivot_longer(cols=-Class,names_to='Group',values_to='Relative_abundance') %>%
  mutate(Group=factor(Group,levels=dend_order),
         Class=factor(Class,levels=rev(c(top30,'Others'))),
         x_position=match(as.character(Group),dend_order))
class_colours <- c(setNames(class_palette[seq_along(top30)],top30),
                   Others='#BDBDBD')

# Use the dendrogram's native leaf positions so branches cannot cross.
# The stacked bars adopt exactly the same left-to-right UPGMA order.
p_dend <- ggplot(ggdendro::segment(ddata)) +
  geom_segment(aes(x = x,y = y,xend = xend,yend = yend),
               linewidth = 0.9,colour = 'black') +
  scale_x_continuous(limits = c(0.5, length(dend_order) + 0.5), expand = c(0,0)) +
  labs(x = NULL, y = 'Bray-Curtis\nDissimilarity') +
  theme_figure +
  theme(panel.border = element_blank(),
        axis.text.x  = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x  = element_blank(),
        axis.line.y  = element_line(colour='black',linewidth = 0.6),
        plot.margin  = margin(5,5,0,5))

p_bar <- ggplot(bar_df,
                aes(x = x_position, y = Relative_abundance, fill = Class)) +
  geom_col(width = 0.85, colour = 'black', linewidth = 0.15) +
  scale_x_continuous(breaks = seq_along(dend_order), labels = dend_order,
                     limits = c(0.5, length(dend_order) + 0.5), expand = c(0,0)) +
  scale_y_continuous(limits = c(0,100.1), expand = expansion(mult = c(0,0))) +
  scale_fill_manual(values = class_colours, breaks = c(top30, 'Others'), drop = F) +
  labs(x    = 'Soil history × Amendment',
       y    = 'Mean relative abundance (%)',
       fill = 'Class') +
  theme_figure +
  theme(axis.text.x      = element_text(angle = 45, hjust = 1),
        legend.key.size  = grid::unit(0.55, 'cm'),
        legend.spacing.y = grid::unit(0.12, 'cm'),
        legend.position  = 'right', 
        plot.margin      = margin(0,5,5,5)) +
  guides(fill = guide_legend(ncol = 1, reverse = TRUE))

# Standalone class dendrogram and stacked-bar figure.
p_bar_legend <- p_bar + guides(fill = guide_legend(ncol = 1, reverse = TRUE))
class_legend <- cowplot::get_legend(p_bar_legend)
class_stack  <- (p_dend / patchwork::plot_spacer() /
                   (p_bar + theme(legend.position = "none"))) +
  patchwork::plot_layout(heights = c(0.8, 0.08, 3))
p_class_combined <- cowplot::plot_grid(class_stack, class_legend, ncol = 2,
                                      rel_widths = c(2.2, 1))
save_figure(p_class_combined, "1b_Combined_Dendrogram_Class_Barplot.png", 14, 12)

# ---- 8. Figure 1C | genus-level Bray-Curtis dbRDA ------
tax_genus   <- trimws(as.character(tax$Genus))
tax_genus[is.na(tax_genus) | tax_genus==''] <- 'Unclassified'
genus_counts <- rowsum(as.matrix(asv),group=tax_genus,reorder=FALSE)
genus_rel    <- vegan::decostand(t(genus_counts),method='total')
stopifnot(all(abs(rowSums(genus_rel)-1)<1e-6))
write.csv(genus_rel,'tables/1c_Genus_Relative_Abundance.csv')
stopifnot(all(env_vars %in% names(meta)))

env_data   <- meta[,env_vars,drop=FALSE]
env_data[] <- lapply(env_data,as.numeric)
stopifnot(!anyNA(env_data),identical(rownames(genus_rel),rownames(env_data)))

# Keep the original complete environmental constraint set and Bray-Curtis metric.
rda_obj <- vegan::capscale(genus_rel ~ pH + EC + ORP + Fe + AP + NitrateN + 
                             AmmoniaN + TotalN + SOC + Dehydrogenase + 
                             Phosphatase + Urease,
          data    = env_data,
          distance = 'bray')
print(summary(rda_obj))

anova_overall <- anova(rda_obj, permutations = n_perm)
anova_terms   <- anova(rda_obj, by = 'margin', permutations = n_perm)
anova_axes    <- anova(rda_obj, by = 'axis', permutations = n_perm)
print(anova_overall);print(anova_terms);print(anova_axes)
write.csv(as.data.frame(anova_overall),'tables/1c_dbRDA_ANOVA_overall.csv')
write.csv(as.data.frame(anova_terms),'tables/1c_dbRDA_ANOVA.csv')
write.csv(as.data.frame(anova_axes),'tables/1c_dbRDA_ANOVA_axes.csv')

envfit_res <- vegan::envfit(rda_obj, env_data, permutations = n_perm, choices = 1:2)
env_scores <- as.data.frame(vegan::scores(envfit_res, display = 'vectors', choices = 1:2))
env_scores$Variable <- rownames(env_scores)
env_scores$r2 <- envfit_res$vectors$r
env_scores$p_value <- envfit_res$vectors$pvals
env_scores$q_value <- p.adjust(env_scores$p_value,method='BH')
write.csv(env_scores,'tables/1c_Environmental_Vectors.csv',row.names=FALSE)

sig_env          <- env_scores %>% filter(q_value < 0.05)
site_scores      <- as.data.frame(vegan::scores(rda_obj, display = 'sites', 
                                                choices = 1:2, scaling = 2))
site_scores$Code <- rownames(site_scores)
site_df          <- site_scores %>% left_join(meta,by='Code')
stopifnot(nrow(site_df)==nrow(meta), !anyNA(site_df$Soiltype), !anyNA(site_df$Treatment))

spec_scores       <- as.data.frame(vegan::scores(rda_obj, display = 'species', 
                                                 choices = 1:2, scaling = 2))
spec_scores$Genus <- rownames(spec_scores)
genus_variance    <- apply(genus_rel, 2, var)
top_genera        <- names(sort(genus_variance,decreasing=TRUE))[seq_len(min(15,ncol(genus_rel)))]
spec_df           <- spec_scores %>% filter(Genus %in% top_genera)
cap_eigen         <- rda_obj$CCA$eig
total_inertia     <- rda_obj$tot.chi
cap1_var          <- round(cap_eigen[1]/total_inertia*100,1)
cap2_var          <- round(cap_eigen[2]/total_inertia*100,1)
site_range        <- max(abs(as.matrix(site_df[,c('CAP1','CAP2')])))
scale_arrows      <- function(df,fraction=0.75) {
  if (nrow(df)==0) return(df)
  arrow_max  <- max(abs(as.matrix(df[,c('CAP1','CAP2')])))
  multiplier <- if (arrow_max>0) fraction*site_range/arrow_max else 1
  df$CAP1    <- df$CAP1*multiplier
  df$CAP2    <- df$CAP2*multiplier
  df
}
spec_df <- scale_arrows(spec_df, fraction = 0.75)
sig_env <- scale_arrows(sig_env, fraction = 0.90)

# Place environmental labels a fixed distance beyond their arrowheads.
env_label_gap <- env_label_gap_fraction * site_range
sig_env <- sig_env %>%
  dplyr::mutate(
    arrow_length = sqrt(CAP1^2 + CAP2^2),
    unit_x  = dplyr::if_else(arrow_length > 0, CAP1 / arrow_length, 0),
    unit_y  = dplyr::if_else(arrow_length > 0, CAP2 / arrow_length, 0),
    label_x = CAP1 + env_label_gap * unit_x,
    label_y = CAP2 + env_label_gap * unit_y,
    label_hjust = dplyr::case_when(unit_x >  0.25 ~ 0,
                                   unit_x < -0.25 ~ 1,
                                   TRUE ~ 0.5),
    label_vjust = dplyr::case_when(abs(unit_x) <= 0.25 & unit_y > 0 ~ 0,
                                   abs(unit_x) <= 0.25 & unit_y < 0 ~ 1,
                                   TRUE ~ 0.5))

p_rda <- ggplot(site_df,
                aes(x = CAP1, y = CAP2, colour = Soiltype, shape = Treatment)) +
  geom_point(size = 6, alpha = 0.9) +
  geom_segment(data = spec_df,aes(x = 0, y = 0, xend = CAP1, yend = CAP2),
               inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(0.20, 'cm')),
               colour = '#363636', linewidth = 0.5, alpha = 0.7) +
  ggrepel::geom_text_repel(data = spec_df, aes(x = CAP1, y = CAP2, label = Genus),
               inherit.aes = FALSE, size = 6, fontface = 'italic', colour = '#363636',
               max.overlaps = Inf, box.padding = 0.3, segment.colour = NA) +
  geom_segment(data = sig_env, aes(x = 0, y = 0, xend = CAP1, yend = CAP2),
               inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(0.25,'cm')),
               colour = '#0072B2', linewidth = 0.5, alpha = 0.7) +
  ggplot2::geom_text(data = sig_env, aes(x = label_x, y = label_y, label = Variable,
                   hjust = label_hjust, vjust = label_vjust),
               inherit.aes = F, size = 6, colour = '#0072B2', show.legend = F) +
  scale_x_continuous(limits = c(-1.3,1))+
  soil_scale() +
  amendment_scale() +
  labs(x = paste0('dbRDA1 (',cap1_var,'%)'),
       y = paste0('dbRDA2 (',cap2_var,'%)')) +
  geom_hline(yintercept = 0, linetype = 'dashed', colour = 'grey75') +
  geom_vline(xintercept = 0, linetype = 'dashed', colour = 'grey75') +
  coord_equal() + theme_figure +
  theme(legend.position = 'right')
save_figure(p_rda, "1c_dbRDA.png", 10, 8)

# ---- 9. Final combined figure ------------------------------
# Panels A/B/C retain the same labels, fonts and colour/shape keys.
# Border linewidths are intentionally different numerically because the
# final cowplot panels occupy different physical proportions: 0.4/0.6/0.6
# was visually calibrated in the preceding version and is retained here.

# A: fixed experimental order, with space for vertical biomass annotations.
p_A <- p_biomass +
  scale_x_discrete(limits = group_order, drop = FALSE,
                   expand = expansion(add = 0.6)) +
  theme(plot.margin = margin(10, 8, 8, 75)) +
  border_theme(combined_borders["A"])

# B: dendrogram leaf order is determined by UPGMA, not experimental order.
p_B_dend <- p_dend + theme(plot.margin = margin(3, 4, 0, 4))
p_B_bar  <- p_bar +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1, size = font_axis_text),
        plot.margin = margin(0, 4, 8, 4)) +
  border_theme(combined_borders["B"])
B_stack <- (p_B_dend / patchwork::plot_spacer() / p_B_bar) +
  patchwork::plot_layout(heights = c(0.75, 0.02, 3))

# Extract class legend from the original plot; the final bar has none.
B_legend <- cowplot::get_legend(
  p_bar + guides(fill = guide_legend(ncol = 1, reverse = TRUE)) +
    theme(legend.position   = "right", legend.direction = "vertical",
          legend.text       = element_text(size = font_legend),
          legend.title      = element_text(size = font_legend_title),
          legend.key.height = grid::unit(0.65, "cm"),
          legend.key.width  = grid::unit(0.5, "cm")))
if (is.null(B_legend)) stop("Could not extract bacterial-class legend")

# C: legend has a separate canvas region so it cannot squash the ordination.
p_C <- p_rda +
  theme(legend.position  = "right", 
        legend.direction = "vertical",
        legend.box       = "vertical",
        legend.key.size  = grid::unit(0.8, "cm"),
        plot.margin      = margin(6, 6, 6, 6)) +
  guides(colour = guide_legend(title.position = "top", order = 1),
         shape  = guide_legend(title.position = "top", order = 2)) +
  border_theme(combined_borders["C"])
C_legend <- cowplot::get_legend(p_C)
if (is.null(C_legend)) stop("Could not extract dbRDA legends")
p_C_no_legend <- p_C + theme(legend.position = "none")

# Align left plot axes prior to placement. Keep original canvas proportions.
aligned_left <- cowplot::align_plots(p_A, p_C_no_legend,
                                     align = "v", axis = "l")
p_A_aligned <- aligned_left[[1]]
p_C_aligned <- aligned_left[[2]]

figure_1 <- cowplot::ggdraw() +
  cowplot::draw_plot(p_A_aligned,
                     x = 0, y = 1 - left_top_fraction,
                     width  = left_fraction - canvas_gap,
                     height = left_top_fraction - canvas_gap) +
  cowplot::draw_plot(p_C_aligned,
                     x = 0, y = 0.015,
                     width  = (left_fraction - canvas_gap) * (1 - C_legend_fraction),
                     height = 1 - left_top_fraction - 0.03) +
  cowplot::draw_grob(C_legend,
                     x = (left_fraction - canvas_gap) * (1 - C_legend_fraction),
                     y = 0.08,
                     width  = (left_fraction - canvas_gap) * C_legend_fraction,
                     height = 1 - left_top_fraction - 0.16) +
  cowplot::draw_plot(B_stack,
                     x = left_fraction + canvas_gap, y = 0.02,
                     width = (1 - left_fraction - 2 * canvas_gap) *
                             (1 - B_legend_fraction), height = 0.94) +
  cowplot::draw_grob(B_legend,
                     x = left_fraction + canvas_gap +
                         (1 - left_fraction - 2 * canvas_gap) *
                         (1 - B_legend_fraction),
                     y = 0.03,
                     width = (1 - left_fraction - 2 * canvas_gap) *
                             B_legend_fraction,
                     height = 0.93) +
  cowplot::draw_plot_label("A", x = 0.006, y = 0.99,
                            size = font_panel, fontface = "bold") +
  cowplot::draw_plot_label("B", x = left_fraction + 0.006, y = 0.99,
                            size = font_panel, fontface = "bold") +
  cowplot::draw_plot_label("C", x = 0.006, y = 1 - left_top_fraction - 0.01,
                            size = font_panel, fontface = "bold")

save_figure(figure_1, "Figure_1.png", figure_width, figure_height)
