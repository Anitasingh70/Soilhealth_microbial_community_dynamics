### Empty heatmap
library(pheatmap)
library(factoextra)

# Read data
df <- read.csv(
  "Supplementary figures/Figure S9B/Raw file/biolog dendrogram.csv",
  row.names = 1,
  check.names = FALSE
)

# rows = substrates
# columns = samples
heat_data <- t(df)

# Heatmap
p <- pheatmap(
  heat_data,
  
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  
  fontsize_row = 8,
  fontsize_col = 10,
  
  # Make all heatmap cells white
  color = "white",
  
  # Keep black borders around tiles
  border_color = "black",
  linewidths = 0.5
)

# Save figure
png(
  "Biolog_heatmap.png",
  width = 10,
  height = 8,
  units = "in",
  res = 600
)

pheatmap(
  heat_data,
  
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  
  fontsize_row = 8,
  fontsize_col = 10,
  
  # Make all heatmap cells white
  color = "white",
  
  border_color = "black",
  linewidths = 0.5
)

dev.off()
