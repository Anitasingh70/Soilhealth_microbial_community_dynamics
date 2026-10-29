
# Export sequences with stable identifiers.

writeFasta <- function(
    data,
    filename,
    id_col = "ASV_ID",
    seq_col = "seq"
) {
  
  stopifnot(
    all(c(id_col, seq_col) %in% names(data))
  )
  
  ids <- as.character(data[[id_col]])
  sequences <- as.character(data[[seq_col]])
  
  # Validate sequence identifiers and sequences
  if (
    anyNA(ids) ||
    anyNA(sequences) ||
    anyDuplicated(ids) ||
    any(!nzchar(ids)) ||
    any(!nzchar(sequences))
  ) {
    stop("Invalid FASTA identifiers or sequences.")
  }
  
  # Create output directory if required
  dir.create(
    dirname(filename),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  # Write FASTA file
  writeLines(
    as.vector(rbind(paste0(">", ids), sequences)),
    con = filename
  )
  
  invisible(filename)
}
