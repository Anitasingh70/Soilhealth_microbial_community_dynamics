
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
