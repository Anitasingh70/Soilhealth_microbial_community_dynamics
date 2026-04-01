##To check assumptions of two-way anova for normality and homogeneity usingh Shapiro & Levene test
library(dplyr)
library(tidyr)
library(car)
library(broom)
library(purrr)

class_tab <- read.csv("Supplementary tables/Table S7/Raw file/class.csv",
                      check.names = FALSE, stringsAsFactors = FALSE)
meta <- read.csv("Supplementary tables/Table S7/Raw file/metadata.csv",
                 stringsAsFactors = FALSE)
head(class_tab)
head(meta)
# Pivot longer
long <- class_tab %>%
  pivot_longer(
    cols = -Class,
    names_to = "Code",
    values_to = "Abundance"
  ) %>%
  left_join(meta, by = "Code")


# ------------------ Ensure factors ------------------
long <- long %>%
  mutate(
    Soiltype = as.factor(Soiltype),
    Treatment = as.factor(Treatment)
  )

# ------------------ Function to check ANOVA assumptions ------------------
check_assumptions <- function(df) {
  fit <- aov(Abundance ~ Soiltype * Treatment, data = df)
  res <- residuals(fit)
  
  # Normality
  sh <- shapiro.test(res)
  
  # Homogeneity
  lev <- leveneTest(Abundance ~ Soiltype * Treatment, data = df)
  
  tibble(
    Class = unique(df$Class),
    Shapiro_p = sh$p.value,
    Levene_p = lev$`Pr(>F)`[1],
    Normality = ifelse(sh$p.value > 0.05, "OK", "NOT OK"),
    Homogeneity = ifelse(lev$`Pr(>F)`[1] > 0.05, "OK", "NOT OK")
  )
}

# ------------------ Run assumption checks per Class ------------------
assumptions <- long %>%
  group_by(Class) %>%
  group_modify(~ check_assumptions(.x))

print(assumptions, n = Inf)
# A tibble: 30 × 5
# Groups:   Class [30]
   Class                   Shapiro_p   Levene_p Normality Homogeneity
   <chr>                       <dbl>      <dbl> <chr>     <chr>      
 1 Acidimicrobiia           0.805    0.0151     OK        NOT OK     
 2 Acidobacteriae           0.170    0.730      OK        OK         
 3 Actinobacteria           0.375    0.508      OK        OK         
 4 Alphaproteobacteria      0.842    0.0605     OK        OK         
 5 Anaerolineae             0.306    0.763      OK        OK         
 6 Bacilli                  0.650    0.841      OK        OK         
 7 Bacteria_Unclassified    0.858    0.553      OK        OK         
 8 Bacteroidia              0.703    0.624      OK        OK         
 9 Blastocatellia           0.498    0.566      OK        OK         
10 Chloroflexia             0.938    0.980      OK        OK         
11 Clostridia               0.000556 0.00000574 NOT OK    NOT OK     
12 Dehalococcoidia          0.365    0.239      OK        OK         
13 Gammaproteobacteria      0.000935 0.102      NOT OK    OK         
14 Gemmatimonadia           0.737    0.0202     OK        NOT OK     
15 KD4-96                   0.0235   0.706      NOT OK    OK         
16 Limnochordia             0.240    0.288      OK        OK         
17 MB-A2-108                0.677    0.103      OK        OK         
18 Methylomirabilia         0.856    0.151      OK        OK         
19 Myxococcia               0.428    0.0351     OK        NOT OK     
20 Nitrospiria              0.344    0.254      OK        OK         
21 Phycisphaerae            0.433    0.938      OK        OK         
22 Planctomycetes           0.599    0.410      OK        OK         
23 Polyangiia               0.0989   0.0455     OK        NOT OK     
24 Rubrobacteria            0.333    0.140      OK        OK         
25 S0134 terrestrial group  0.153    0.267      OK        OK         
26 TK10                     0.145    0.708      OK        OK         
27 Thermoleophilia          0.142    0.888      OK        OK         
28 Verrucomicrobiia         0.592    0.781      OK        OK         
29 Vicinamibacteria         0.192    0.185      OK        OK         
30 bacteriap25              0.156    0.388      OK        OK   

# Save results
write.csv(
  assumptions,
  "Tables/S7_ANOVA_Assumptions_Class.csv",
  row.names = FALSE
)

problem_classes <- c(
  "Clostridia", "Gammaproteobacteria", "KD4-96",
  "Acidimicrobiia", "Gemmatimonadia", "Myxococcia", "Polyangiia"
)

long <- long %>%
  mutate(
    Abundance_transformed = ifelse(
      Class %in% problem_classes,
      asin(sqrt(Abundance / 100)),   # arcsine for problematic classes
      Abundance                     # untouched for others
    )
  )

assumptions_after <- long %>%
  group_by(Class) %>%
  group_modify(~ check_assumptions(.x %>% 
                                     mutate(Abundance = Abundance_transformed)))

print(assumptions_after, n = Inf)
# A tibble: 30 × 5
# Groups:   Class [30]
   Class                   Shapiro_p Levene_p Normality Homogeneity
   <chr>                       <dbl>    <dbl> <chr>     <chr>      
 1 Acidimicrobiia             0.773  0.0297   OK        NOT OK     
 2 Acidobacteriae             0.170  0.730    OK        OK         
 3 Actinobacteria             0.375  0.508    OK        OK         
 4 Alphaproteobacteria        0.842  0.0605   OK        OK         
 5 Anaerolineae               0.306  0.763    OK        OK         
 6 Bacilli                    0.650  0.841    OK        OK         
 7 Bacteria_Unclassified      0.858  0.553    OK        OK         
 8 Bacteroidia                0.703  0.624    OK        OK         
 9 Blastocatellia             0.498  0.566    OK        OK         
10 Chloroflexia               0.938  0.980    OK        OK         
11 Clostridia                 0.221  0.000992 OK        NOT OK     
12 Dehalococcoidia            0.365  0.239    OK        OK         
13 Gammaproteobacteria        0.0219 0.226    NOT OK    OK         
14 Gemmatimonadia             0.475  0.0226   OK        NOT OK     
15 KD4-96                     0.0284 0.641    NOT OK    OK         
16 Limnochordia               0.240  0.288    OK        OK         
17 MB-A2-108                  0.677  0.103    OK        OK         
18 Methylomirabilia           0.856  0.151    OK        OK         
19 Myxococcia                 0.664  0.0180   OK        NOT OK     
20 Nitrospiria                0.344  0.254    OK        OK         
21 Phycisphaerae              0.433  0.938    OK        OK         
22 Planctomycetes             0.599  0.410    OK        OK         
23 Polyangiia                 0.0552 0.158    OK        OK         
24 Rubrobacteria              0.333  0.140    OK        OK         
25 S0134 terrestrial group    0.153  0.267    OK        OK         
26 TK10                       0.145  0.708    OK        OK         
27 Thermoleophilia            0.142  0.888    OK        OK         
28 Verrucomicrobiia           0.592  0.781    OK        OK         
29 Vicinamibacteria           0.192  0.185    OK        OK         
30 bacteriap25                0.156  0.388    OK        OK 

# ------------------- Input -----------------------
# long should already exist and must contain:
# Class, Code, Abundance, Abundance_transformed, Soiltype, Treatment
#
# Abundance_transformed already prepared (arcsine sqrt for problem classes)

# Use the transformed column for analysis
long_for_anova <- long %>%
  mutate(Abundance_forANOVA = Abundance_transformed)

# ------------------- Fit ANOVAs per Class -------------------

anova_results <- long %>%
  group_by(Class) %>%
  nest() %>%
  mutate(
    model  = purrr::map(data, ~ aov(Abundance ~ Soiltype * Treatment, data = .x)),
    tidied = purrr::map(model, broom::tidy)
  ) %>%
  dplyr::select(Class, tidied) %>%       # <-- explicitly dplyr
  tidyr::unnest(cols = tidied)

anova_results <- anova_results %>%
  mutate(
    Significance = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  )
View(anova_results)
print(anova_results)
# A tibble: 120 × 8
# Groups:   Class [30]
   Class               term                  df    sumsq  meansq statistic  p.value Significance
   <chr>               <chr>              <dbl>    <dbl>   <dbl>     <dbl>    <dbl> <chr>       
 1 Bacilli             Soiltype               2  61.9    31.0      5.79     0.00807 **          
 2 Bacilli             Treatment              2   0.0427  0.0214   0.00400  0.996   ns          
 3 Bacilli             Soiltype:Treatment     4  47.8    11.9      2.24     0.0917  ns          
 4 Bacilli             Residuals             27 144.      5.35    NA       NA       ns          
 5 Alphaproteobacteria Soiltype               2  18.9     9.44     3.72     0.0374  *           
 6 Alphaproteobacteria Treatment              2   1.53    0.764    0.301    0.742   ns          
 7 Alphaproteobacteria Soiltype:Treatment     4   9.57    2.39     0.943    0.454   ns          
 8 Alphaproteobacteria Residuals             27  68.5     2.54    NA       NA       ns          
 9 Actinobacteria      Soiltype               2  33.6    16.8      4.68     0.0179  *           
10 Actinobacteria      Treatment              2   4.88    2.44     0.680    0.515   ns          
# ℹ 110 more rows
# ℹ Use `print(n = ...)` to see more rows


OR do this, the results are the same for both
library(dplyr)
library(tidyr)
library(broom)
library(purrr)

class_tab <- read.csv("/home/student7/Documents/class.csv",
                      check.names = FALSE, stringsAsFactors = FALSE)

meta <- read.csv("/home/student7/Documents/AnitaSingh/metadata.csv",
                 stringsAsFactors = FALSE)

# Pivot longer
long <- class_tab %>%
  pivot_longer(
    cols = -Class,
    names_to = "Code",
    values_to = "Abundance"
  ) %>%
  left_join(meta, by = "Code")

anova_results <- long %>%
  dplyr::group_by(Class) %>%
  tidyr::nest() %>%
  dplyr::mutate(
    model = purrr::map(data, ~ aov(Abundance ~ Soiltype * Treatment, data = .x)),
    tidied = purrr::map(model, broom::tidy)
  ) %>%
  dplyr::select(Class, tidied) %>%
  tidyr::unnest(tidied)


final <- anova_results %>%
  dplyr::filter(term %in% c("Soiltype", "Treatment", "Soiltype:Treatment")) %>%
  dplyr::select(Class, term, p.value) %>%
  dplyr::mutate(
    sig = dplyr::case_when(
      p.value < 0.001 ~ "<0.001***",
      p.value < 0.01  ~ paste0(round(p.value, 3), "**"),
      p.value < 0.05  ~ paste0(round(p.value, 3), "*"),
      TRUE            ~ paste0(round(p.value, 3), "ns")
    )
  ) %>%
  tidyr::pivot_wider(
    names_from = term,
    values_from = sig
  )

print(final)
# A tibble: 90 × 5
# Groups:   Class [30]
   Class                p.value Soiltype  Treatment `Soiltype:Treatment`
   <chr>                  <dbl> <chr>     <chr>     <chr>               
 1 Bacilli             0.00807  0.008**   NA        NA                  
 2 Bacilli             0.996    NA        0.996ns   NA                  
 3 Bacilli             0.0917   NA        NA        0.092ns             
 4 Alphaproteobacteria 0.0374   0.037*    NA        NA                  
 5 Alphaproteobacteria 0.742    NA        0.742ns   NA                  
 6 Alphaproteobacteria 0.454    NA        NA        0.454ns             
 7 Actinobacteria      0.0179   0.018*    NA        NA                  
 8 Actinobacteria      0.515    NA        0.515ns   NA                  
 9 Actinobacteria      0.210    NA        NA        0.21ns              
10 Gammaproteobacteria 0.000697 <0.001*** NA        NA                  
# ℹ 80 more rows
# ℹ Use `print(n = ...)` to see more rows

write.csv(final,
          "/home/student7/Documents/ANOVA_Class_results.csv",
          row.names = FALSE)
