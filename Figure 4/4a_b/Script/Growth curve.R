# --------------------------------------------------------------------
#  Ecoplate OD Pipeline: 
#  tidy data + fit growth curves + plot + export + PCA
#
#  Author: CM
#  Date: 2025-10-07
# --------------------------------------------------------------------

# --- Housekeeping ----------------------------------------------------
rm(list = ls())  # clear environment (optional)

# Optionally auto-install any missing packages (comment out if undesired)
# pkgs <- c("readxl","dplyr","tidyr","readr","ggplot2","growthcurver",
#           "purrr","rlang","ggtext", "ggrepel")
# to_install <- pkgs[!(pkgs %in% installed.packages()[, "Package"])]
# if (length(to_install)) install.packages(to_install)

# --- Packages --------------------------------------------------------
library(readxl)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(growthcurver)
library(purrr)
library(rlang)
library(ggtext)
library(textshape)
library(ggpubr)
library(ggrepel)

# --- Paths (edit if your project uses different locations) ----------
PATH_XLSX    <- "/home/student7/Documents/Biolog/data_raw/all_od.xlsx"                 # wide input OD data
PATH_GROUPS  <- "/home/student7/Documents/Biolog/data_raw/Biolog substrate groups.csv" # Substrate & Group/Code map
PATH_META    <- "/home/student7/Documents/Biolog/data_raw/anita_meta.csv"              # meta data including sample code
OUT_TIDY     <- "/home/student7/Documents/Biolog/data_processed/all_od_tidy.csv"
OUT_PARAMS   <- "/home/student7/Documents/Biolog/data_processed/ecoplate growth curve parameters.csv"
OUT_PROBLEMS <- "/home/student7/Documents/Biolog/data_processed/ecoplate problem wells.csv"
OUT_KMAX     <- "/home/student7/Documents/Biolog/data_processed/ecoplate maximum growth rates.csv"
OUT_KMAX_MATRIX <- "/home/student7/Documents/Biolog/data_processed/sample substrate matrix.csv"
FIG_DIR         <- "/home/student7/Documents/Biolog/figures"
FIG_GROWTH      <- file.path(FIG_DIR, "Growth curves all substrates.png")
FIG_GROWTH_CODE <- file.path(FIG_DIR, "Growth curves all substrates with code.png")
FIG_KMAX        <- file.path(FIG_DIR, "Max growth rates.png")
FIG_PCA         <-file.path(FIG_DIR,  "Ecoplate PCA.png") 

# Create output folders if needed
invisible(dir.create(dirname(OUT_TIDY), recursive = TRUE, showWarnings = FALSE))
invisible(dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE))

# =============================
# Part 1 — Read & Tidy the data
# =============================

stopifnot(file.exists(PATH_XLSX))

# Read the first two header rows (1: substrate names over triplets; 2: replicate labels)
hdr <- read_excel(PATH_XLSX, sheet = 1, col_names = FALSE, n_max = 2)
n_cols <- ncol(hdr)

# Build column names: NOTE the order is Hours (col1), Treatment (col2)
subs <- as.character(hdr[1, 3:n_cols])
reps <- as.character(hdr[2, 3:n_cols])
col_names <- c("Hours", "Treatment", paste0(subs, "_", reps))

# Read data rows and assign names
dat <- read_excel(PATH_XLSX, sheet = 1, col_names = FALSE, skip = 2)
names(dat) <- col_names

# Reshape wide → long, coerce types, and order
od_tidy <- dat %>%
  mutate(
    Hours = suppressWarnings(as.numeric(Hours)),
    Treatment = toupper(as.character(Treatment))
  ) %>%
  pivot_longer(
    cols = -c(Hours, Treatment),
    names_to  = c("Substrate", "Replicate"),
    names_sep = "_",
    values_to = "OD"
  ) %>%
  mutate(
    Replicate = readr::parse_number(Replicate)  # 1, 2, 3
  ) %>%
  select(Hours, Treatment, Substrate, Replicate, OD) %>%
  arrange(Treatment, Hours, Substrate, Replicate)

# Join substrate categories (Group, Code) and compute Days
stopifnot(file.exists(PATH_GROUPS))
cat_map <- read.csv(PATH_GROUPS, check.names = FALSE)
od_cat <- merge(od_tidy, cat_map, by = "Substrate", all = FALSE)

od_cat <- od_cat %>%
  mutate(Days = Hours / 24) %>%
  select(Days, Substrate, Group, Code, Treatment, Replicate, OD)

# Save tidy table
write.csv(od_cat, OUT_TIDY, row.names = FALSE)
message("Saved tidy data → ", OUT_TIDY)

# ============================================
# Part 2 — Fit growth curves & make the plots
# ============================================

df <- read.csv(OUT_TIDY, check.names = FALSE)

# 0) Ensure numeric
df <- df %>%
  mutate(
    Days = suppressWarnings(as.numeric(Days)),
    OD   = suppressWarnings(as.numeric(OD))
  )

# Optional cosmetic line breaks for very long substrate labels
fix_names <- function(x){
  x[x == "2-Hydroxy-Benzoic Acid"] <- "2-Hydroxy-Benzoic\nAcid"
  x[x == "4-Hydroxy-Benzoic Acid"] <- "4-Hydroxy-Benzoic\nAcid"
  x[x == "D-Galactonic Acid y-Lactone"] <- "D-Galactonic\nAcid y-Lactone"
  x[x == "Glycyl-L-Glutamic Acid"] <- "Glycyl-L-Glutamic\nAcid"
  x[x == "B-Methyl-D-Glucoside"] <- "B-Methyl-\nD-Glucoside"
  x[x == "D,L-a-Glycerol-Phosphate"] <- "D,L-a-Glycerol-\nPhosphate"
  x[x == "N-Acetyl-D-Glucosamine"] <- "N-Acetyl-\nD-Glucosamine"
  x[x == "Pyruvic Acid Methyl Ester"] <- "Pyruvic Acid\nMethyl Ester"
  x[x == "Glucose-1-Phosphate"] <- "Glucose-1-\nPhosphate"
  x
}

df$Substrate <- fix_names(df$Substrate)

# 1) Grouping variables (include if present, in this order)
group_vars <- c("Replicate")
if ("Group" %in% names(df))     group_vars <- c("Group", group_vars)
if ("Treatment" %in% names(df)) group_vars <- c("Treatment", group_vars)
if ("Substrate" %in% names(df)) group_vars <- c("Substrate", group_vars)

# 2) Nest by group
by_grp <- df %>%
  arrange(across(any_of(c("Substrate","Treatment","Group","Replicate","Days")))) %>%
  group_by(across(all_of(group_vars))) %>%
  tidyr::nest()

# Helper: clean each group (drop NAs, sort, average duplicate time points)
prep_curve <- function(d){
  d %>%
    transmute(Days = as.numeric(Days), OD = as.numeric(OD)) %>%
    filter(is.finite(Days), is.finite(OD)) %>%
    arrange(Days) %>%
    group_by(Days) %>%
    summarise(OD = mean(OD, na.rm = TRUE), .groups = "drop")
}

# Safe wrapper for SummarizeGrowth
safe_sg <- purrr::safely(SummarizeGrowth, otherwise = NULL)

# Logistic closed-form for predictions
logistic_pred <- function(t, k, n0, r) {
  n0s <- ifelse(is.finite(n0) & n0 > 0, n0, .Machine$double.eps)
  k / (1 + ((k - n0s) / n0s) * exp(-r * t))
}

# 3) Clean, validate, fit, and predict
fits <- by_grp %>%
  mutate(
    data_clean = map(data, prep_curve),
    n_pts      = map_int(data_clean, nrow),
    od_range   = map_dbl(
      data_clean,
      ~ if (nrow(.x) == 0) 0 else diff(range(.x$OD))
    ),
    ok         = (n_pts >= 5) & (od_range > 0),
    
    fit_obj = map2(
      data_clean, ok,
      ~ {
        if (.y) {
          safe_sg(.x$Days, .x$OD)
        } else {
          list(
            result = NULL,
            error  = simpleError(
              "insufficient data: need ≥5 points and nonzero OD range"
            )
          )
        }
      }
    ),
    
    result  = map(fit_obj, "result"),
    err_msg = map_chr(
      fit_obj,
      ~ if (is.null(.x$error)) NA_character_ else conditionMessage(.x$error)
    ),
    
    # params: UNCLASS gcvals -> named vector -> tibble row
    params  = map(
      result,
      ~ if (is.null(.x)) {
        tibble()
      } else {
        v <- unclass(.x$vals)
        tibble::as_tibble_row(as.list(v))
      }
    ),
    
    # Smooth predictions from the closed-form using fitted params, else NA
    pred_df = pmap(
      list(data_clean, params, ok),
      function(dcl, par_row, ok_flag) {
        tmin <- if (nrow(dcl) > 0) min(dcl$Days) else NA_real_
        tmax <- if (nrow(dcl) > 0) max(dcl$Days) else NA_real_
        
        if (!is.finite(tmin) || !is.finite(tmax)) {
          return(tibble(Days = numeric(0), pred = numeric(0)))
        }
        
        newt <- seq(tmin, tmax, length.out = 200)
        
        if (!ok_flag || nrow(par_row) == 0) {
          tibble(Days = newt, pred = NA_real_)
        } else {
          tibble(
            Days = newt,
            pred = logistic_pred(
              newt,
              k  = par_row$k,
              n0 = par_row$n0,
              r  = par_row$r
            )
          )
        }
      }
    )
  )

# 4) Parameter table (include Kmax = r)
param_summary <- fits %>%
  select(all_of(group_vars), n_pts, od_range, err_msg, params) %>%
  unnest(params, keep_empty = TRUE) %>%
  relocate(all_of(group_vars)) %>%
  rename(Kmax = r)  # growthcurver's r = max specific growth rate

write.csv(param_summary, OUT_PARAMS, row.names = FALSE)
message("Saved curve parameters → ", OUT_PARAMS)

# 5) Predictions for plotting
pred_all <- fits %>% select(all_of(group_vars), pred_df) %>% unnest(pred_df)

# 6) Plot fitted curves (facets by Treatment × Substrate when available)

# Aesthetics for lines
aes_line <- aes(Days, pred)
if ("Group" %in% names(df)) {
  aes_line <- modifyList(aes_line, aes(color = factor(Group),
                                       group = interaction(!!!syms(group_vars))))
} else {
  aes_line <- modifyList(aes_line, aes(color = factor(Replicate),
                                       group = interaction(!!!syms(group_vars))))
}

# order substrates for plotting (edit if your set differs)
pred_all$Substrate <- ordered(pred_all$Substrate, levels = c(
  "Phenylethylamine","Putrescine",
  "Glycyl-L-Glutamic\nAcid","L-Arginine","L-Asparagine","L-Phenylalanine","L-Serine","L-Threonine",
  "D-Cellobiose","D-Mannitol", "D-Xylose",  "D,L-a-Glycerol-\nPhosphate", "Glucose-1-\nPhosphate",  
  "i-Erythritol", "N-Acetyl-\nD-Glucosamine",  "D-Galactonic\nAcid y-Lactone",   "a-D-Lactose",   "B-Methyl-\nD-Glucoside",
  "2-Hydroxy-Benzoic\nAcid",  "4-Hydroxy-Benzoic\nAcid",
  "Pyruvic Acid\nMethyl Ester",  "D-Galacturonic Acid",   "D-Glucosaminic Acid",   
  "D-Malic Acid",  "Itaconic Acid",  "a-Keto-Butyric Acid",  "y-Amino-Butyric Acid",
  "Glycogen",   "Tween 40",  "Tween 80",  "a-Cyclodextrin"
))


p <- ggplot() +
  geom_line(data = pred_all, mapping = aes_line, linewidth = 0.75, na.rm = TRUE) +
  scale_linetype_manual(values = c('twodash','dotdash','dotted')) +
  theme(panel.background = element_blank(),
        legend.title     = element_blank(),
        axis.text        = element_text(size = 8, colour = "black"),
        strip.text       = element_text(size = 8, colour = 'black'),
        text             = element_text(size = 12),
        panel.border     = element_rect(fill = NA, colour = "black", linewidth = 1),
        legend.key       = element_blank()) +
  scale_colour_manual(values = c(
    "Amines"                      = "red",
    "Amino acids"                 = "#2A6EBB",
    "Carbohydrates"               = "#F0AB00",
    "Carboxylic and acetic acids" = "#C50086",
    "Polymers"                    = "#7D5CC6",
    "Phenolic compounds"          = "#E37222"
  )) +
  labs(y = "OD", x = "Time (days)",
       color = if ("Group" %in% names(df)) "Group" else "Replicate",
       linetype = "Replicate", shape = "Replicate") +
  guides(colour = "none")

if (all(c("Substrate","Treatment") %in% names(df))) {
  p <- p + facet_grid(Treatment ~ Substrate, scales = "free_y")
} else if ("Substrate" %in% names(df)) {
  p <- p + facet_wrap(~ Substrate, scales = "free_y")
} else if ("Treatment" %in% names(df)) {
  p <- p + facet_wrap(~ Treatment, scales = "free_y")
}

print(p)

ggsave(FIG_GROWTH, plot = p, width = 45, height = 15, units = "cm", dpi = 300, bg = "white")
message("Saved plot → ", FIG_GROWTH)

# 7) Problems list (insufficient data / failed fits)
problems <- param_summary %>% filter(!is.na(err_msg))
if (nrow(problems)) {
  message("Groups with issues:")
  print(problems %>% select(all_of(group_vars), n_pts, od_range, err_msg))
}
write.csv(problems, OUT_PROBLEMS, row.names = FALSE)

# ---------------------------------------------------------------
# (Optional) Alternate view: curves faceted by substrate CODE
# ---------------------------------------------------------------

# Build pred_all with added Code for faceting
pred_all2 <- pred_all %>% left_join(df %>% select(Substrate, Code) %>% distinct(), by = "Substrate")

# order coded substrates
pred_all2$Code <- ordered(pred_all2$Code, levels = c(
  "AM1","AM2",
  "AA1","AA2","AA3","AA4","AA5","AA6",
  "CH1","CH2","CH3","CH4","CH5","CH6","CH7","CH8","CH9","CH10",
  "PH1", "PH2",
  "CX1","CX2","CX3","CX4","CX5","CX6","CX7",
  "P1","P2","P3","P4"
))

# add breakline in long group name for plotting
pred_all2$Group[pred_all2$Group == "Carboxylic and acetic acids"] <- "Carboxylic &\nacetic acids"

plot1 <- ggplot(pred_all2, aes(x = Days, y = pred, colour = Group, group = Replicate)) +
  geom_line() +
  facet_grid(Treatment ~ Code) +
  theme(panel.background = element_blank(),
        legend.title     = element_blank(),
        axis.text        = element_text(size = 8, colour = "black"),
        strip.text       = element_text(size = 8, colour = 'black'),
        text             = element_text(size = 12),
        panel.border     = element_rect(fill = NA, colour = "black", linewidth = 1),
        legend.key       = element_blank()) +
  xlab("Time (days)") +
  ylab("OD590") +
  scale_colour_manual(values = c(
    "Amines"                      = "red",
    "Amino acids"                 = "#2A6EBB",
    "Carbohydrates"               = "#F0AB00",
    "Carboxylic &\nacetic acids"  = "#C50086",
    "Polymers"                    = "#7D5CC6",
    "Phenolic compounds"          = "#E37222"
  ))
print(plot1)

ggsave(FIG_GROWTH_CODE, plot = plot1, 
       width = 45, height = 15, units = "cm", dpi = 300, bg = "white")
message("Saved plot → ", FIG_GROWTH_CODE)

# ---------------------------------------------------------------
# Part 3 — Summarise & plot maximum growth rate (Kmax)
# ---------------------------------------------------------------

param_sum <- param_summary %>%
  group_by(Treatment, Substrate) %>%
  summarise(mean = mean(Kmax), n = length(Kmax), sd = sd(Kmax), se = sd/sqrt(n), .groups = "drop")

code_df <- df %>% select(Substrate, Code, Group) %>% distinct()
param_sum <- merge(param_sum, code_df, by = "Substrate", all = FALSE)

write.csv(param_sum, OUT_KMAX, row.names = FALSE)
message("Saved Kmax summary → ", OUT_KMAX)

# minor label cosmetics
param_sum$Group[param_sum$Group == "Carboxylic and acetic acids"] <- "Carboxylic &\nacetic acids"

# colour map
group_colours <- c(
  "Amines"                      = "red",
  "Amino acids"                 = "#2A6EBB",
  "Carbohydrates"               = "#F0AB00",
  "Carboxylic &\nacetic acids"  = "#C50086",
  "Polymers"                    = "#7D5CC6",
  "Phenolic compounds"          = "#E37222"
)

# order substrate codes for plotting (edit if your set differs)
param_sum$Code <- ordered(param_sum$Code, levels = c(
  "AM1","AM2",
  "AA1","AA2","AA3","AA4","AA5","AA6",
  "CH1","CH2","CH3","CH4","CH5","CH6","CH7","CH8","CH9","CH10",
  "PH1", "PH2",
  "CX1","CX2","CX3","CX4","CX5","CX6","CX7",
  "P1","P2","P3","P4"
))

# Bar chart of mean Kmax by substrate code & treatment
p2 <- param_sum %>%
  ggplot(aes(x = Code, y = mean, fill = Group)) +
  geom_bar(stat = "identity", colour = 'black') +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.3) +
  scale_fill_manual(values = group_colours) +
  facet_wrap(~ Treatment) +
  labs(x = "Substrate", y = expression(paste("Max growth rate (OD ", day^-1, ")"))) +
  theme(panel.background = element_blank(),
        legend.title     = element_blank(),
        axis.text        = element_text(size = 8, colour = "black"),
        strip.text       = element_text(size = 12, colour = 'black'),
        text             = element_text(size = 14, colour = 'black'),
        axis.text.x      = element_text(size = 7, colour = "black", angle = 90, vjust = 0.5, hjust = 1),
        panel.border     = element_rect(fill = NA, colour = "black", linewidth = 1))
print(p2)

ggsave(FIG_KMAX, plot = p2, width = 30, height = 25, units = "cm", dpi = 300, bg = "white")
message("Saved plot → ", FIG_KMAX)

# ---------------------------------------------------------------
# Part 4 — Make sample substrate matrix with max growth rate (Kmax)
# ---------------------------------------------------------------

# reshape param_summary into a sample C-source matrix
kmax_wide <- param_summary %>% 
  left_join(df %>% select(Substrate, Code) %>% distinct(), by = "Substrate") %>%  # add Code
  ungroup() %>%                                                             # drop any lingering groups
  mutate(Sample = paste(Treatment, Replicate, sep = "_")) %>% 
  select(Sample, Code, Kmax) %>%
  pivot_wider(names_from = Code, values_from = Kmax,
              values_fill = 1e-9) %>%            # fill missing combos with 1e-9
  mutate(across(where(is.numeric), ~ ifelse(is.na(.x) | .x == 0, 1e-9, .x))) %>% # replace 0s with 1e-9
  column_to_rownames("Sample")

#replace NA values with 0 (very small values to indicate low rate, but PCA can't have 0)
kmax_wide[is.na(kmax_wide)] <- 0.0000000001

write.csv(kmax_wide, OUT_KMAX_MATRIX, row.names = TRUE)
message("Saved sample substrate matrix → ", OUT_KMAX_MATRIX)

# ---------------------------------------------------------------
# Part 5 — Ecoplate PCA
# ---------------------------------------------------------------
pca <- prcomp(kmax_wide, center = TRUE, scale = TRUE)
print(pca)
plot(pca, type = "l")
summary(pca)

# Making the pretty pca plot format using ggplot ------------------------

# the contribution to the total variance for each component
percentVar <- pca$sdev^2 / sum(pca$sdev^2)
percentVar <- round(100 * percentVar)

#pca plots
# Extract PC axes for plotting
meta      <- read.csv(PATH_META) %>% subset(Ecoplate == "Y")
PCAvalues <- data.frame(Soil_type = meta$Soil_type, Treatment = meta$Treatment, pca$x)

# Extract loadings of the variables
PCAloadings <- data.frame(Variables = rownames(pca$rotation), pca$rotation)

pca_plot <- ggplot(PCAvalues, aes(x = PC1, y = PC2, colour = Soil_type)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  geom_text_repel(data=PCAloadings, aes(x=PC1*15, y=PC2*15, label = Variables), size=3, colour="black")+
  geom_segment(data = PCAloadings,
               aes(x = 0, y = 0, xend = (PC1*15), yend = (PC2*15)),
               arrow = arrow(length = unit(1/2, "picas")),
               color = "black", alpha = 0.5) +
  geom_point(size = 3, aes(shape = Treatment)) +
  stat_chull(geom = "polygon", alpha = 0.1, aes(fill = Soil_type)) +
  
  # annotate("text", x = (PCAloadings$PC1*16), y = (PCAloadings$PC2*16),
  #          label = PCAloadings$Variables, size = 3) +
  theme(panel.background = element_blank(),
        legend.title     = element_blank(),
        axis.text        = element_text(size = 14, colour = "black"),
        text             = element_text(size = 16, face = "bold"),
        panel.border     = element_rect(fill = NA, colour = "black", linewidth = 1),
        legend.key       = element_blank(),
        aspect.ratio     = 1)
pca_plot

ggsave(FIG_PCA, plot = pca_plot, width = 29, height = 15, units = "cm", dpi = 300, bg = "white")
message("Saved plot → ", FIG_PCA)

# --- End of script ---------------------------------------------------

### For Kmax growth curve mega figure

library(dplyr)
library(ggplot2)
library(forcats)

# ============================================================
# 1. Ensure Code is present (DO THIS ONCE)
# ============================================================

code_map <- df %>%
  select(Substrate, Code) %>%
  distinct()

param_summary <- param_summary %>%
  left_join(code_map, by = "Substrate")

pred_all <- pred_all %>%
  left_join(code_map, by = "Substrate") %>%
  ungroup()

# ============================================================
# 2. Mean Kmax ranking (WITHIN each treatment)
# ============================================================

kmax_rank <- param_summary %>%
  filter(!is.na(Kmax)) %>%
  group_by(Treatment, Code) %>%
  summarise(
    mean_Kmax = mean(Kmax, na.rm = TRUE),
    .groups = "drop"
  )

# ============================================================
# 3. Prepare data for MEGA plot (ordered per treatment)
# ============================================================

treatment_order <- c(
  "C_J","C_R","C_V",
  "N_J","N_R","N_V",
  "O_J","O_R","O_V"
)

plot_data <- pred_all %>%
  left_join(kmax_rank, by = c("Treatment", "Code")) %>%
  filter(
    Treatment %in% treatment_order,
    !is.na(mean_Kmax)
  ) %>%
  group_by(Treatment) %>%
  arrange(desc(mean_Kmax), .by_group = TRUE) %>%
  mutate(
    facet_id = paste(Treatment, Code, sep = " | ")
  ) %>%
  ungroup() %>%
  mutate(
    Treatment = factor(Treatment, levels = treatment_order),
    facet_id  = factor(facet_id, levels = unique(facet_id))
  )

# ============================================================
# 4. Kmax-ranked MEGA figure
# ============================================================

p_kmax_mega <- ggplot(
  plot_data,
  aes(
    x = Days,
    y = pred,
    colour = Group,
    group  = Replicate
  )
) +
  geom_line(linewidth = 0.6, na.rm = TRUE) +
  
  facet_wrap(
    ~ facet_id,
    nrow = 9,
    scales = "fixed"
  ) +
  
  scale_x_continuous(
    breaks = c(0, 2, 4, 6, 8),
    limits = c(0, 8)
  ) +
  
  scale_colour_manual(
    values = c(
      "Amines"                      = "red",
      "Amino acids"                 = "#2A6EBB",
      "Carbohydrates"               = "#F0AB00",
      "Carboxylic and acetic acids" = "#C50086",
      "Polymers"                    = "#7D5CC6",
      "Phenolic compounds"          = "#E37222"
    ),
    name = "Substrate category"
  ) +
  
  labs(
    x = "Time (days)",
    y = "OD590"
  ) +
  
  theme_bw() +
  theme(
    panel.grid       = element_blank(),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.4),
    
    strip.text       = element_text(size = 6, face = "bold"),
    
    axis.text        = element_text(size = 7),
    axis.title       = element_text(size = 11, face = "bold"),
    
    legend.position  = "bottom",
    legend.title     = element_text(size = 10, face = "bold"),
    legend.text      = element_text(size = 9),
    
    panel.spacing.x  = unit(0.15, "lines"),
    panel.spacing.y  = unit(0.4, "lines")
  )

# ============================================================
# 5. Save figure
# ============================================================

ggsave(
  file.path(FIG_DIR, "Mega_growth_curves_9groups_Kmax_ranked.png"),
  p_kmax_mega,
  width  = 55,
  height = 28,
  units  = "cm",
  dpi    = 600,
  bg     = "white"
)

       
### For AUC based growth curve mega figure

library(dplyr)
library(ggplot2)
library(forcats)

# ============================================================
# 1. AUC summary (ranking WITHIN each treatment)
# ============================================================

auc_rank <- param_summary %>%
  filter(!is.na(auc_e)) %>%
  group_by(Treatment, Code) %>%
  summarise(
    mean_AUC = mean(auc_e, na.rm = TRUE),
    .groups = "drop"
  )

# ============================================================
# 2. Function: single-group AUC-ranked growth curves
# ============================================================

plot_group_growth_auc <- function(group_id, pred_all, auc_rank, out_file) {
  
  pred_all2 <- pred_all %>% ungroup()
  
  # AUC-based order for this group
  sub_order <- auc_rank %>%
    filter(Treatment == group_id) %>%
    arrange(desc(mean_AUC)) %>%
    pull(Code) %>%
    unique()
  
  df_plot <- pred_all2 %>%
    filter(
      Treatment == group_id,
      Code %in% sub_order
    ) %>%
    mutate(Code = factor(Code, levels = sub_order, ordered = TRUE))
  
  p <- ggplot(
    df_plot,
    aes(Days, pred, colour = Group, group = Replicate)
  ) +
    geom_line(linewidth = 0.7, na.rm = TRUE) +
    facet_wrap(~ Code, nrow = 1, drop = FALSE) +
    coord_fixed(ratio = 1) +
    theme_bw() +
    theme(
      panel.grid   = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      strip.text   = element_text(size = 8, face = "bold"),
      axis.text.x  = element_text(size = 7),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.title   = element_text(size = 9, face = "bold"),
      legend.position = "none"
    ) +
    labs(
      title = paste("Community-level substrate utilisation (AUC-ranked):", group_id),
      x = "Time (days)",
      y = "OD590"
    ) +
    scale_colour_manual(values = c(
      "Amines"                      = "red",
      "Amino acids"                 = "#2A6EBB",
      "Carbohydrates"               = "#F0AB00",
      "Carboxylic and acetic acids" = "#C50086",
      "Polymers"                    = "#7D5CC6",
      "Phenolic compounds"          = "#E37222"
    ))
  
  ggsave(out_file, p, width = 48, height = 6, units = "cm", dpi = 300, bg = "white")
}

# ============================================================
# 3. Save 9 individual AUC-ranked plots
# ============================================================

groups_9 <- c("C_J","C_R","C_V",
              "N_J","N_R","N_V",
              "O_J","O_R","O_V")

for (g in groups_9) {
  plot_group_growth_auc(
    group_id = g,
    pred_all = pred_all,
    auc_rank = auc_rank,
    out_file = file.path(FIG_DIR, paste0("Growth_curves_AUC_", g, ".png"))
  )
}

# ============================================================
# 4. Prepare data for AUC-ranked MEGA plot
# ============================================================

treatment_order <- c(
  "C_J","C_R","C_V",
  "N_J","N_R","N_V",
  "O_J","O_R","O_V"
)

plot_data_auc <- pred_all %>%
  ungroup() %>%
  left_join(auc_rank, by = c("Treatment", "Code")) %>%
  filter(Treatment %in% treatment_order) %>%
  group_by(Treatment) %>%
  arrange(desc(mean_AUC), .by_group = TRUE) %>%
  mutate(
    facet_id = paste(Treatment, Code, sep = " | ")
  ) %>%
  ungroup() %>%
  mutate(
    Treatment = factor(Treatment, levels = treatment_order),
    facet_id  = factor(facet_id, levels = unique(facet_id))
  )

# ============================================================
# 5. AUC-ranked MEGA plot (9 rows, Y-axis kept)
# ============================================================

p_auc_mega <- ggplot(
  plot_data_auc,
  aes(Days, pred, colour = Group, group = Replicate)
) +
  geom_line(linewidth = 0.6) +
  facet_wrap(~ facet_id, nrow = 9, scales = "fixed") +
  scale_x_continuous(breaks = c(0,2,4,6,8), limits = c(0,8)) +
  scale_colour_manual(
    values = c(
      "Amines"                      = "red",
      "Amino acids"                 = "#2A6EBB",
      "Carbohydrates"               = "#F0AB00",
      "Carboxylic and acetic acids" = "#C50086",
      "Polymers"                    = "#7D5CC6",
      "Phenolic compounds"          = "#E37222"
    ),
    name = "Substrate category"
  ) +
  labs(x = "Time (days)", y = "OD590") +
  theme_bw() +
  theme(
    panel.grid       = element_blank(),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.4),
    strip.text       = element_text(size = 6, face = "bold"),
    axis.text        = element_text(size = 7),
    axis.title       = element_text(size = 11, face = "bold"),
    legend.position  = "bottom",
    legend.title     = element_text(size = 10, face = "bold"),
    legend.text      = element_text(size = 9),
    panel.spacing.x  = unit(0.15, "lines"),
    panel.spacing.y  = unit(0.4, "lines")
  )

ggsave(
  file.path(FIG_DIR, "Mega_growth_curves_9groups_AUC_ranked.png"),
  p_auc_mega,
  width  = 55,
  height = 28,
  units  = "cm",
  dpi    = 600,
  bg     = "white"
)
       
       
       
       
