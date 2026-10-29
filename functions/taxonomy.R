
# Combine DADA2's sample x sequence count table
# and SILVA taxonomy reliably.

taxonomy <- function(taxa, seqtab.nochim) {
  
  # Check and align sequence identifiers
  if (!identical(rownames(taxa), colnames(seqtab.nochim))) {
    
    if (!setequal(rownames(taxa), colnames(seqtab.nochim))) {
      stop("Taxonomy and ASV sequence identifiers do not match.")
    }
    
    taxa <- taxa[colnames(seqtab.nochim), , drop = FALSE]
  }
  
  ranks <- c(
    "Kingdom", "Phylum", "Class", "Order",
    "Family", "Genus", "Species"
  )
  
  result <- as.data.frame(
    taxa,
    stringsAsFactors = FALSE
  )
  
  # Add missing taxonomy ranks
  for (rank in setdiff(ranks, names(result))) {
    result[[rank]] <- NA_character_
  }
  
  result <- result[, ranks, drop = FALSE]
  
  # Preserve the representative sequence
  result$seq <- rownames(result)
  
  # Generate a taxonomic lineage label
  result$taxon <- apply(
    result[, ranks, drop = FALSE],
    1,
    function(x) {
      paste(ifelse(is.na(x), "NA", x), collapse = "_")
    }
  )
  
  # Assign ASV identifiers
  result$ASV_ID <- sprintf(
    "ASV%d",
    seq_len(nrow(result))
  )
  
  # Match count data by nucleotide sequence
  count <- t(
    seqtab.nochim[, result$seq, drop = FALSE]
  )
  
  result <- cbind(
    result,
    as.data.frame(count, check.names = FALSE)
  )
  
  rownames(result) <- result$ASV_ID
  
  return(result)
}
