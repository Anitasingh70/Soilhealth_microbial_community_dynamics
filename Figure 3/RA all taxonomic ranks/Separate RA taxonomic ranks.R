library(dplyr)
library(RColorBrewer)
library(reshape2)
library(ggplot2)

# ---------------------- Load Input Table -----------------------------
tax <- read.csv(
  "/home/student7/Documents/AnitaSingh/ASVtaxonomy relative abundance.csv",
  row.names = 1,
  check.names = FALSE
)
head(tax)

library(dplyr)
library(tidyr)

tax_cols <- c("Kingdom","Phylum","Class","Order","Family","Genus")
abund_cols <- setdiff(colnames(tax), tax_cols)

phylum_RA <- tax %>%
  group_by(Phylum) %>%
  summarise(across(all_of(abund_cols), sum, na.rm = TRUE)) %>%
  ungroup()

class_RA <- tax %>%
  group_by(Class) %>%
  summarise(across(all_of(abund_cols), sum, na.rm = TRUE)) %>%
  ungroup()

order_RA <- tax %>%
  group_by(Order) %>%
  summarise(across(all_of(abund_cols), sum, na.rm = TRUE)) %>%
  ungroup()

family_RA <- tax %>%
  group_by(Family) %>%
  summarise(across(all_of(abund_cols), sum, na.rm = TRUE)) %>%
  ungroup()

genus_RA <- tax %>%
  group_by(Genus) %>%
  summarise(across(all_of(abund_cols), sum, na.rm = TRUE)) %>%
  ungroup()

write.csv(phylum_RA, "Phylum_relative_abundance.csv", row.names = FALSE)
write.csv(class_RA,  "Class_relative_abundance.csv", row.names = FALSE)
write.csv(order_RA,  "Order_relative_abundance.csv", row.names = FALSE)
write.csv(family_RA, "Family_relative_abundance.csv", row.names = FALSE)
write.csv(genus_RA,  "Genus_relative_abundance.csv", row.names = FALSE)
