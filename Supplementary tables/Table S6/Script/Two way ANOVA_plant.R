############################################################
# Plant growth responses to soil type and amendments
# Two-way ANOVA, assumption checks, Tukey HSD,
# and mean ± SE summary for supplementary table
#
# Factors:
#   Soiltype   : Conventional (C), Organic (O), Natural (N)
#   Treatment  : RDF (R), Vermicompost (V), Jeevamrit (J)
#
# Replicates: n = 4 per Soiltype × Treatment
############################################################

# ------------------------------
# Load required packages
# ------------------------------
library(dplyr)
library(car)
library(multcomp)
library(multcompView)
library(emmeans)

# ------------------------------
# 1. Load plant metadata
# ------------------------------
df <- read.csv(
  "Supplementary tables/Table S6/Raw file/plantmetadata.csv",
  check.names = FALSE
)

# Preview
head(df)

# ------------------------------
# 2. Variables analysed
# ------------------------------
vars_raw <- c(
  "FW", "DW", "RDW", "SDW",
  "Shootlength", "Rootlength"
)

# ------------------------------
# 3. Assumption checks
#    Shapiro–Wilk (normality of residuals)
#    Levene’s test (homogeneity of variance)
# ------------------------------
assumption_results <- list()

for (v in vars_raw) {
  
  model <- aov(as.formula(paste(v, "~ Soiltype * Treatment")), data = df)
  
  assumption_results[[v]] <- list(
    Shapiro_p = shapiro.test(residuals(model))$p.value,
    Levene_p  = leveneTest(
      as.formula(paste(v, "~ Soiltype * Treatment")),
      data = df
    )$`Pr(>F)`[1]
  )
}

assumption_results

# ------------------------------
# 4. Log-transform selected variables
#    (based on assumption diagnostics)
# ------------------------------
df <- df %>%
  mutate(
    log_FW          = log(FW),
    log_DW          = log(DW),
    log_RDW         = log(RDW),
    log_Shootlength = log(Shootlength),
  )

vars_trans <- c(
  "log_FW", "log_DW", "log_RDW",
  "SDW",
  "log_Shootlength", "Rootlength"
)

# ------------------------------
# 5. Two-way ANOVA
# ------------------------------
anova_results <- list()

for (v in vars_trans) {
  model <- aov(as.formula(paste(v, "~ Soiltype * Treatment")), data = df)
  anova_results[[v]] <- summary(model)
}

# Example output
anova_results$log_FW

# ------------------------------
# 6. Tukey HSD post-hoc tests
# ------------------------------
tukey_results <- list()

for (v in vars_trans) {
  model <- aov(as.formula(paste(v, "~ Soiltype * Treatment")), data = df)
  tukey_results[[v]] <- TukeyHSD(model)
}

# Example
tukey_results$log_FW

# ------------------------------
# 7. Compact letter display
# ------------------------------
get_letters <- function(model, factor_name) {
  
  tuk <- TukeyHSD(model)
  pvals <- tuk[[factor_name]][, 4]
  names(pvals) <- rownames(tuk[[factor_name]])
  
  multcompLetters(pvals)$Letters
}

letters_results <- list()

for (v in vars_trans) {
  
  model <- aov(as.formula(paste(v, "~ Soiltype * Treatment")), data = df)
  
  letters_results[[v]] <- list(
    Soiltype     = tryCatch(get_letters(model, "Soiltype"), error = function(e) NULL),
    Treatment    = tryCatch(get_letters(model, "Treatment"), error = function(e) NULL),
    Interaction  = tryCatch(get_letters(model, "Soiltype:Treatment"), error = function(e) NULL)
  )
}

# Example
letters_results$SDW

# ------------------------------
# 8. Mean ± SE calculation
# ------------------------------
df <- df %>%
  mutate(Soil_Treat = paste(Soiltype, Treatment, sep = "_"))

summary_df <- df %>%
  group_by(Soil_Treat) %>%
  summarise(
    across(
      all_of(vars_raw),
      list(
        mean = ~mean(.),
        SE   = ~sd(.) / sqrt(n())
      ),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )

summary_df

