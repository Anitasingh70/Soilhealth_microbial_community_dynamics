rm(list = ls())
# =====================================================
# Two-way ANOVA
# =====================================================

# =====================================================
# 1. LOAD LIBRARIES
# =====================================================
library(dplyr)
library(tidyr)
library(car)            # Levene + Type II ANOVA
library(emmeans)        # Estimated marginal means
library(multcomp)       # cld()
library(multcompView)   # multcompLetters4
library(purrr)

# =====================================================
# 2. LOAD & CLEAN DATA
# =====================================================
df <- read.csv(
  "/home/student7/Downloads/soilmetadata.csv",
  check.names = FALSE
)

# Clean column names
colnames(df) <- gsub(" ", "_", colnames(df))

# Convert to factors
df <- df %>%
  mutate(
    Soiltype  = factor(Soiltype),
    Treatment = factor(Treatment),
    Replicate = factor(Replicate)
  )

# =====================================================
# 3. ASSUMPTION CHECKS (RAW DATA)
# =====================================================
vars <- c(
  "pH","EC","ORP","Fe","AP","NitrateN","AmmoniaN","TotalN",
  "SOC","Dehydrogenase","Phosphatase","Urease"
)

assumption_results <- list()

for(v in vars){
  
  model <- aov(as.formula(paste(v, "~ Soiltype * Treatment")), data = df)
  
  shapiro <- shapiro.test(residuals(model))
  lev     <- leveneTest(as.formula(paste(v, "~ Soiltype * Treatment")), data = df)
  
  assumption_results[[v]] <- data.frame(
    Variable   = v,
    Shapiro_p  = shapiro$p.value,
    Levene_p   = lev$`Pr(>F)`[1]
  )
}

assumption_results <- bind_rows(assumption_results)
print(assumption_results)

# =====================================================
# 4. DATA TRANSFORMATION
# =====================================================
df_tr <- df

log_vars <- c(
  "EC","ORP","Fe","AP","NitrateN","AmmoniaN","TotalN",
  "Dehydrogenase","Phosphatase","Urease"
)

df_tr[log_vars] <- log10(df_tr[log_vars] + 1)

# Arcsine–sqrt for SOC (%)
df_tr$SOC <- asin(sqrt(df_tr$SOC / 100))

# =====================================================
# 5. TWO-WAY ANOVA + TUKEY (emmeans)
# =====================================================
run_tw_anova <- function(var){
  
  model <- lm(
    as.formula(paste(var, "~ Soiltype * Treatment")),
    data = df_tr
  )
  
  anova_res <- Anova(model, type = 2)
  
  em_soil  <- emmeans(model, ~ Soiltype)
  em_trt   <- emmeans(model, ~ Treatment)
  em_inter <- emmeans(model, ~ Soiltype:Treatment)
  
  list(
    Variable = var,
    ANOVA = anova_res,
    Tukey_Soiltype    = cld(em_soil,  Letters = letters),
    Tukey_Treatment   = cld(em_trt,   Letters = letters),
    Tukey_Interaction = cld(em_inter, Letters = letters)
  )
}

anova_results <- lapply(vars, run_tw_anova)
names(anova_results) <- vars

# Example outputs
anova_results$pH$ANOVA
anova_results$AP$Tukey_Soiltype
anova_results$AP$Tukey_Treatment
anova_results$pH$Tukey_Interaction

# =====================================================
# 6. SUMMARY TABLE (MEAN ± SE + INTERACTION LETTERS)
# =====================================================
get_summary_table <- function(data, response){
  
  model <- aov(
    as.formula(paste0(response, " ~ interaction(Soiltype, Treatment)")),
    data = data
  )
  
  tuk <- TukeyHSD(model)
  letters <- multcompView::multcompLetters4(model, tuk)
  
  # Extract grouping letters
  groups <- data.frame(
    Group   = names(letters[[1]]$Letters),
    Letters = letters[[1]]$Letters
  ) %>%
    dplyr::mutate(
      Soiltype  = sub("\\..*", "", Group),
      Treatment = sub(".*\\.", "", Group)
    ) %>%
    dplyr::select(Soiltype, Treatment, Letters)
  
  # Mean ± SE
  summary_df <- data %>%
    dplyr::group_by(Soiltype, Treatment) %>%
    dplyr::summarise(
      Mean = mean(.data[[response]], na.rm = TRUE),
      SE   = sd(.data[[response]], na.rm = TRUE) / sqrt(dplyr::n()),
      .groups = "drop"
    ) %>%
    dplyr::left_join(groups, by = c("Soiltype", "Treatment")) %>%
    dplyr::mutate(
      Result = paste0(
        round(Mean, 2), " ± ",
        round(SE, 2), " (", Letters, ")"
      )
    ) %>%
    dplyr::select(Soiltype, Treatment, Result)
  
  colnames(summary_df)[3] <- response
  return(summary_df)
}

final_table <- purrr::reduce(
  purrr::map(vars, ~ get_summary_table(df, .x)),
  dplyr::left_join,
  by = c("Soiltype", "Treatment")
)

print(final_table)

write.csv(
  final_table,
  "soil_properties_summary.csv",
  row.names = FALSE
)
