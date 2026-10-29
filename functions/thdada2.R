
# Paired-end DADA2 processing.
# No global paths or implicit filename parsing.

thdada2 <- function(fnFs, fnRs, sample_ids, output_dir,
                    maxEE = c(2, 2), truncQ = 2, multithread = FALSE) {
  
  stopifnot(
    length(fnFs) == length(fnRs),
    length(fnFs) == length(sample_ids),
    length(sample_ids) > 0L,
    !anyDuplicated(sample_ids),
    all(file.exists(fnFs)),
    all(file.exists(fnRs))
  )
  
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  filt_dir <- file.path(output_dir, "filtered")
  dir.create(filt_dir, recursive = TRUE, showWarnings = FALSE)
  
  filtFs <- setNames(
    file.path(filt_dir, paste0(sample_ids, "_R1_filtered.fastq.gz")),
    sample_ids
  )
  
  filtRs <- setNames(
    file.path(filt_dir, paste0(sample_ids, "_R2_filtered.fastq.gz")),
    sample_ids
  )
  
  # Quality filtering
  filt <- dada2::filterAndTrim(
    fnFs, filtFs,
    fnRs, filtRs,
    maxN = 0,
    maxEE = maxEE,
    truncQ = truncQ,
    rm.phix = TRUE,
    compress = TRUE,
    multithread = multithread
  )
  
  rownames(filt) <- sample_ids
  
  utils::write.csv(
    filt,
    file.path(output_dir, "dada2_filtering.csv")
  )
  
  good <- filt[, "reads.out"] > 0 &
    file.exists(filtFs) &
    file.exists(filtRs)
  
  if (!all(good)) {
    stop(
      "No reads retained for: ",
      paste(sample_ids[!good], collapse = ", "),
      ". Inspect DADA2 filtering report."
    )
  }
  
  # Learn error rates
  errF <- dada2::learnErrors(
    unname(filtFs),
    multithread = multithread
  )
  
  errR <- dada2::learnErrors(
    unname(filtRs),
    multithread = multithread
  )
  
  # Denoise forward and reverse reads
  # Explicitly process each sample to ensure that dadaF and dadaR
  # are always lists, even when only one sample is present.
  
  dadaF <- lapply(
    unname(filtFs),
    function(f) {
      dada2::dada(
        f,
        err = errF,
        multithread = multithread
      )
    }
  )
  
  dadaR <- lapply(
    unname(filtRs),
    function(f) {
      dada2::dada(
        f,
        err = errR,
        multithread = multithread
      )
    }
  )
  
  names(dadaF) <- sample_ids
  names(dadaR) <- sample_ids
  
  # Merge paired reads
  mergers <- dada2::mergePairs(
    dadaF,
    unname(filtFs),
    dadaR,
    unname(filtRs),
    verbose = FALSE
  )
  
  # Ensure mergers is a named list
  if (inherits(mergers, "data.frame")) {
    mergers <- list(mergers)
  }
  
  names(mergers) <- sample_ids
  
  # Merge paired reads
  mergers <- dada2::mergePairs(
    dadaF, unname(filtFs),
    dadaR, unname(filtRs),
    verbose = FALSE
  )
  
  names(mergers) <- sample_ids
  
  # Construct ASV table
  seqtab <- dada2::makeSequenceTable(mergers)
  seqtab <- seqtab[sample_ids, , drop = FALSE]
  
  # Remove chimeras
  nochim <- dada2::removeBimeraDenovo(
    seqtab,
    method = "consensus",
    multithread = multithread,
    verbose = TRUE
  )
  
  if (!ncol(nochim)) {
    stop("No non-chimeric ASVs remain.")
  }
  
  # Track reads through each processing stage
  getN <- function(x) {
    sum(dada2::getUniques(x))
  }
  
  track <- data.frame(
    SampleID = sample_ids,
    Input = filt[sample_ids, "reads.in"],
    Filtered = filt[sample_ids, "reads.out"],
    Denoised_F = vapply(dadaF[sample_ids], getN, numeric(1)),
    Denoised_R = vapply(dadaR[sample_ids], getN, numeric(1)),
    Merged = vapply(mergers[sample_ids], getN, numeric(1)),
    Nonchim = rowSums(nochim)[sample_ids],
    check.names = FALSE
  )
  
  utils::write.csv(
    track,
    file.path(output_dir, "read_tracking.csv"),
    row.names = FALSE
  )
  
  # ASV sequence-length distribution
  utils::write.csv(
    as.data.frame(table(nchar(colnames(nochim)))),
    file.path(output_dir, "ASV_length_distribution.csv"),
    row.names = FALSE
  )
  
  # Save non-chimeric sequence table
  saveRDS(
    nochim,
    file.path(output_dir, "sequence_table_nochim.rds")
  )
  
  return(nochim)
}
