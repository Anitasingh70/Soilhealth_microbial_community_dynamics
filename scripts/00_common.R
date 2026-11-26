# ------------------------------------------------------------------------------
# 00_common.R
# -----------------------------------------------------------------------------
# Shared configuration and analysis functions | source before running figure scripts
suppressPackageStartupMessages(
  {library(dplyr); 
  library(tidyr); 
  library(car);
  library(ggplot2); 
  library(vegan); 
  library(emmeans);
  library(cowplot);
  library(patchwork);
  library(grid);
  library(ComplexHeatmap);
  library(circlize);
  library(ggh4x)
    })

set.seed(123)

dir.create('figures', showWarnings = FALSE, recursive = TRUE)
dir.create('tables', showWarnings = FALSE, recursive = TRUE)

soil_levels <- c('C', 'N', 'O'); amend_levels <- c('R', 'J', 'V')
groups      <- as.vector(t(outer(soil_levels, amend_levels, paste, sep = '_')))

soil_colors  <- c(C = '#F8766D',      N = '#00BA38', O = '#619CFF')
soil_names   <- c(C = 'Conventional', N = 'Natural', O = 'Organic')
amend_names  <- c(R = '100% RDF', J = 'Jeevamrit', V = 'Vermicompost')
amend_shapes <- c(R = 17,         J = 16,          V = 15)
group_colours <- c("Carbohydrates"      = "#F4A582",
                   "Amino acids"        = "#92C5DE",
                   "Carboxylic and acetic acids"   = "#B2ABD2",
                   "Polymers"           = "#B8E186",
                   "Amines"             = "#FDDBC7",
                   "Phenolic compounds" = "#D5A6BD")

env_vars <- c('pH', 'EC', 'ORP', 'Fe', 'AP', 'NitrateN', 'AmmoniaN', 
              'TotalN', 'SOC', 'Dehydrogenase', 'Phosphatase', 'Urease')

read_meta <- function(){
 m <- read.csv('data/meta.csv', check.names = FALSE)
 stopifnot(all(c('Code', 'Soiltype', 'Treatment', 
                 'Shoot_dry_weight', 'Root_dry_weight', 
                 env_vars) %in% names(m)), !anyDuplicated(m$Code))
 m$Soiltype  <- factor(m$Soiltype,  levels = soil_levels)
 m$Treatment <- factor(m$Treatment, levels = amend_levels)
 m$Group     <- factor(paste(m$Soiltype, m$Treatment, sep = '_'), 
                       levels = groups)
 stopifnot(!anyNA(m$Group)); m
}

theme_fig <- function(base = 18){theme_classic(base_size = base)+
    theme(panel.border = element_rect(colour = 'black', fill = NA, linewidth = .6), 
          panel.grid   = element_blank(), 
          axis.line    = element_blank(), 
          axis.ticks   = element_blank(), 
          axis.title   = element_text(size = 20, colour = 'black'), 
          axis.text    = element_text(size = 14, colour = 'black'), 
          strip.text   = element_text(size = 16), 
          legend.title = element_text(size = 17), 
          legend.text  = element_text(size = 14))}

save_fig <- function(p, name, w = 14, h = 9){ggsave(file.path('figures', name), 
                                             p, width = w, height = h, dpi = 400, 
                                             bg = 'white', limitsize = FALSE)}

write_tbl <- function(x, name){write.csv(x, file.path('tables', name), 
                                         row.names = FALSE)}

# Balanced-design treatment factor tests: model on raw or log1p-transformed values.
# eta2 values are fractions of the TOTAL corrected SS, so they are comparable
# within a response and sum to <= 1 (unlike partial eta-squared).
fit_factor <- function(y, m, response, transform = FALSE){
 d <- m; d$Y <- if(transform) log1p(y) else y
 if(any(!is.finite(d$Y))) stop('Non-finite response: ', response)
 a   <- anova(lm(Y~Soiltype*Treatment, data = d))
 sst <- sum(a[['Sum Sq']]); eff <- c('Soiltype', 'Treatment', 'Soiltype:Treatment')
 data.frame(Response = response, 
            Effect      = c('Soil history', 'Amendment', 'Interaction'), 
            eta2        = as.numeric(a[eff, 'Sum Sq'])/sst, 
            p           = as.numeric(a[eff, 'Pr(>F)']), 
            F           = as.numeric(a[eff, 'F value']), 
            df          = as.numeric(a[eff, 'Df']), 
            residual_df = as.numeric(a['Residuals', 'Df']))
}

# For multivariate distances the PERMANOVA R2 is displayed directly.
# by='terms' uses sequential factorial tests and R2 allocations.
# The balanced design supports interpretation of these allocations.
fit_permanova <- function(dist_obj, metadata, response, nperm = 9999){
 stopifnot(attr(dist_obj, 'Size') ==nrow(metadata))
 a <- vegan::adonis2(dist_obj~Soiltype*Treatment, data = metadata, permutations = nperm, by = 'terms')
 eff <- c('Soiltype', 'Treatment', 'Soiltype:Treatment')
 out <- data.frame(Response    = response, 
                   Effect      = c('Soil history', 'Amendment', 'Interaction'), 
                   eta2        = as.numeric(a[eff, 'R2']), 
                   p           = as.numeric(a[eff, 'Pr(>F)']), 
                   F           = as.numeric(a[eff, 'F']), 
                   df          = as.numeric(a[eff, 'Df']), 
                   residual_df = as.numeric(a['Residual', 'Df']))
 list(table = out, raw = a)
}

read_bacteria <- function(meta){
 d    <- read.csv('data/allthedata_16s.csv', row.names = 1, check.names = FALSE)
 taxa <- d[, c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus'), 
          drop = FALSE]
 x    <- as.matrix(d[, setdiff(names(d), names(taxa)), 
                    drop = FALSE]);storage.mode(x)<-'numeric'
 stopifnot(!anyNA(x), all(x>= 0), all(x == floor(x)), 
           setequal(colnames(x), meta$Code))
 list(tax = taxa, counts = x, meta = meta[match(colnames(x), meta$Code), ,
                                          drop = FALSE])
}

read_ec <- function(meta){
 e       <- read.csv('data/picrust2.csv', check.names = FALSE)
 e       <- e[!is.na(e[['function']])&nzchar(e[['function']]), , drop = FALSE]
 samples <- intersect(meta$Code, names(e)); stopifnot(length(samples)==nrow(meta),
                                                      !anyDuplicated(e[['function']]))
 mm      <- as.matrix(e[, samples, drop = FALSE]);storage.mode(mm)<-'double';
 stopifnot(all(is.finite(mm)), all(mm>=0), all(colSums(mm)>0))
 mm      <- sweep(mm, 2, colSums(mm), '/');rownames(mm)<-e[['function']]
 list(relative = mm, meta = meta[match(samples, meta$Code), , drop = FALSE])
}

trapezoid <- function(t, y){o<-order(t);t<-t[o];y<-y[o];stopifnot(length(t)>=2, all(diff(t)>0), all(is.finite(y)));sum(diff(t)*(head(y, -1)+tail(y, -1))/2)}
read_ecoplate <- function(){
 d <- read.csv('data/ecoplate.csv', check.names = FALSE)
 stopifnot(all(c('Days', 'OD', 'Treatment', 'Replicate', 'Substrate',
                 'Group', 'Code')%in% names(d)))
 d <- d%>%mutate(Plate_ID = paste(Treatment, Replicate, sep = '_'),
                 Soiltype = factor(sub('_.*', '', Treatment), 
                                   levels = soil_levels),
                 Amendment = factor(sub('.*_', '', Treatment), 
                                    levels = amend_levels))
 stopifnot(!anyNA(d$Soiltype), !anyNA(d$Amendment), all(is.finite(d$OD)), 
           all(d$OD>=0), !anyDuplicated(d[c('Plate_ID', 'Code', 'Days')]))
 d
}

ecoplate_auc <- function(){
 d <- read_ecoplate()
 a <- d %>%
   group_by(Plate_ID, Soiltype, Amendment, Treatment, Replicate, Code, 
                   Substrate, Group) %>%
   summarise(AUC = trapezoid(Days, OD), .groups = 'drop')
 key  <- a %>% distinct(Plate_ID, Soiltype, Amendment, Treatment)
 wide <- a %>% dplyr::select(Plate_ID, Code, AUC) %>% 
   pivot_wider(names_from = Code, values_from = AUC)
 xx   <- as.matrix(wide[, -1, drop = FALSE]);
 rownames(xx)<-wide$Plate_ID;storage.mode(xx)<-'double';
 stopifnot(all(is.finite(xx)), all(rowSums(xx)>0))
 list(long = a, metadata = key[match(rownames(xx), key$Plate_ID), , 
                               drop = FALSE], matrix = xx)
}
