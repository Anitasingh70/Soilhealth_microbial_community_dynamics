Table S14
install.packages("ineq")
library(vegan)
library(ineq)

# -----------------------------------
# 1. Read data
# -----------------------------------
df <- read.csv(
  "/home/student7/Documents/72hourr1.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# -----------------------------------
# 2. Set sample names
# -----------------------------------
rownames(df) <- df$Sample

# remove sample column
df <- df[, -1]

# convert all columns to numeric
df[] <- lapply(df, as.numeric)

# -----------------------------------
# 3. Shannon diversity
# -----------------------------------
shannon <- diversity(
  df,
  index = "shannon"
)

# -----------------------------------
# 4. Simpson diversity
# vegan gives:
# 1 - D
# -----------------------------------
simpson <- diversity(
  df,
  index = "simpson"
)

# -----------------------------------
# 5. Species richness (S)
# number of utilized substrates
# -----------------------------------
S <- specnumber(df)

# total activity
N <- rowSums(df)

# -----------------------------------
# 6. Pielou's evenness
# J = H / ln(S)
# -----------------------------------
pielou <- shannon / log(S)

# -----------------------------------
# 7. Margalef richness
# (S - 1) / ln(N)
# -----------------------------------
margalef <- (S - 1) / log(N)

# -----------------------------------
# 8. McIntosh index
# U = sqrt(sum(n_i^2))
# McIntosh diversity = (N - U)/(N - sqrt(N))
# -----------------------------------

mcintosh <- apply(df, 1, function(x){
  
  N <- sum(x)
  
  U <- sqrt(sum(x^2))
  
  (N - U) / (N - sqrt(N))
})

# -----------------------------------
# 9. Gini coefficient
# -----------------------------------
gini <- apply(df, 1, function(x){
  
  ineq(x, type = "Gini")
})

# -----------------------------------
# 10. Final table
# -----------------------------------
diversity_indices <- data.frame(
  Sample = rownames(df),
  Shannon = shannon,
  Simpson = simpson,
  Pielou_Evenness = pielou,
  Margalef = margalef,
  McIntosh = mcintosh,
  Gini = gini
)

print(diversity_indices)

# -----------------------------------
# 11. Save results
# -----------------------------------
write.csv(
  diversity_indices,
  "Ecoplate_Diversity_Indices_72h.csv",
  row.names = FALSE
)
