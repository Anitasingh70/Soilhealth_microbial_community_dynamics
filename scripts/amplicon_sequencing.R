# ============================================================================
# 16S rRNA bioinformatics: raw paired FASTQ -> data/allthedata_16s.csv
# Run from Soilhealth_microbial_community_dynamics.RProj project root:
# source('scripts/Amplicon_sequencing_reproducible.R')
# ============================================================================

# ---- Configuration -----------------------------------------------------------

raw_dir       <- 'data_raw_16s'
functions_dir <- 'functions'
output_dir    <- 'outputs/16S'
final_file    <- 'data/allthedata_16s.csv'
metadata_file <- 'data/meta.csv'

# Download SILVA v138.2 DADA2-formatted training FASTA and place it here.
# This external reference is not supplied in this package.
silva_train <- 'data_raw_16s/silva_nr99_v138.2_toSpecies_trainset.fa.gz'

# FASTQ naming expected: SAMPLE_R1_combined.fq.gz and SAMPLE_R2_combined.fq.gz
forward_suffix <- '_1.fq.gz'
reverse_suffix <- '_2.fq.gz'
forward_primer <- 'GTGYCAGCMGCCGCGGTAA'   # 515F
reverse_primer <- 'GGACTACNVGGGTWTCTAAT'  # 806R

# Filtering
min_length <- 252L
max_length <- 254L
exclude_genera <- c('Thermus') 

# Optional contaminants identified by exact sequence (recommended; ASV numbers
# are not stable across independent DADA2 runs): one 'seq' column in this CSV.
contaminants_file <- 'data_raw_16s/contaminant_sequences.csv'

# Use only the samples listed in meta.csv for the final downstream data table.
# This excludes negative controls if those controls are absent from metadata,
# while retaining them during ASV inference and contamination QC.
require_metadata <- TRUE
multithread      <- FALSE # portable across operating systems; set TRUE if supported

# ---- Requirements and helpers ------------------------------------------------

required_packages <- c('dada2', 'Biostrings', 'phyloseq')
missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                               logical(1), quietly = TRUE)]
if (length(missing_packages)) stop('Install R packages: ', paste(missing_packages, collapse = ', '))
for (f in c('thdada2.R', 'taxonomy.R', 'writeFasta.R')) {
  file <- file.path(functions_dir, f)
  if (!file.exists(file)) stop('Missing helper: ', file)
  source(file, local = FALSE)
}
if (!dir.exists(raw_dir)) stop('Missing raw FASTQ directory: ', raw_dir)
if (!file.exists(silva_train)) stop('Missing SILVA reference FASTA: ', silva_train)
if (require_metadata && !file.exists(metadata_file)) stop('Missing metadata: ', metadata_file)
dir.create(output_dir,          recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(final_file), recursive = TRUE, showWarnings = FALSE)

# ---- Identify and validate paired FASTQs -------------------------------------
files <- list.files(raw_dir, full.names = TRUE, recursive = FALSE)
files <- files[file.info(files)$isdir == FALSE]
fwd   <- files[endsWith(basename(files), forward_suffix)]
rev   <- files[endsWith(basename(files), reverse_suffix)]
if (!length(fwd) || length(fwd) != length(rev))
  stop('Paired FASTQ files not found or forward/reverse counts differ.')
ids_f <- substr(basename(fwd), 1, nchar(basename(fwd)) - nchar(forward_suffix))
ids_r <- substr(basename(rev), 1, nchar(basename(rev)) - nchar(reverse_suffix))
if (anyDuplicated(ids_f) || anyDuplicated(ids_r) || !setequal(ids_f, ids_r))
  stop('Forward/reverse sample identifiers are duplicated or do not match.')
ids <- sort(ids_f)
fnFs <- fwd[match(ids, ids_f)]
fnRs <- rev[match(ids, ids_r)]
message('Found ', length(ids), ' matched FASTQ pairs.')

# ---- Preliminary N filtering for cutadapt ---------

pre_dir <- file.path(output_dir, 'pre_filter_N')
dir.create(pre_dir, recursive = TRUE, showWarnings = FALSE)
pre_F <- file.path(pre_dir, paste0(ids, '_R1_noN.fastq.gz'))
pre_R <- file.path(pre_dir, paste0(ids, '_R2_noN.fastq.gz'))
pre_counts <- dada2::filterAndTrim(fnFs, pre_F, fnRs, pre_R,
                                   maxN = 0, multithread = multithread,
                                   compress = TRUE)
rownames(pre_counts) <- ids
utils::write.csv(pre_counts, file.path(output_dir, 'pre_filter_N_counts.csv'))
if (any(pre_counts[, 'reads.out'] == 0))
  stop('Zero reads after preliminary filtering: ',
       paste(ids[pre_counts[, 'reads.out'] == 0], collapse = ', '))

# ---- Cutadapt primer trimming -----------------------------------------------

cutadapt <- "/full/path/to/cutadapt"
if (!file.exists(cutadapt)) {stop("Cutadapt executable not found at: ", cutadapt)}
cut_ver <- system2(cutadapt, '--version', stdout = TRUE, stderr = TRUE)
message('Cutadapt version: ', paste(cut_ver, collapse = ' '))

rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
trim_dir <- file.path(output_dir, 'cutadapt')
dir.create(trim_dir, recursive = TRUE, showWarnings = FALSE)
trim_F <- file.path(trim_dir, paste0(ids, '_R1_trimmed.fastq.gz'))
trim_R <- file.path(trim_dir, paste0(ids, '_R2_trimmed.fastq.gz'))

for (i in seq_along(ids)) {
  args <- c('-g', forward_primer, '-a', rc(reverse_primer),
            '-G', reverse_primer, '-A', rc(forward_primer),
            '-n', '2', '--discard-untrimmed',
            '-o', trim_F[i], '-p', trim_R[i], pre_F[i], pre_R[i])
  # system2 uses an argument vector, rather than parsing pasted shell strings.
  log_file <- file.path(trim_dir, paste0(ids[i], '.log'))
  status <- suppressWarnings(system2(cutadapt, args = args,
                                     stdout = log_file, stderr = log_file))
  if (!identical(as.integer(status), 0L) ||
      !file.exists(trim_F[i]) || !file.exists(trim_R[i]))
    stop('Cutadapt failed for ', ids[i], '. See ', log_file)
}

# ---- DADA2, chimera removal and taxonomy -------------------------------------

seqtab_nochim <- thdada2(trim_F, 
                         trim_R, 
                         ids, 
                         output_dir  = file.path(output_dir, 'dada2'),
                         maxEE       = c(2, 2), 
                         truncQ      = 2, 
                         multithread = multithread)
taxa <- dada2::assignTaxonomy(seqtab_nochim, 
                              refFasta    = silva_train,
                              multithread = multithread)
asv_table <- taxonomy(taxa, seqtab_nochim)
utils::write.csv(asv_table, 
                 file.path(output_dir, 'ASV_table_with_taxonomy.csv'),
                 row.names = FALSE)

# ---- Phyloseq and genus-level aggregation -----------------------------------
# agglomerate by Genus prior to downstream filtering.
# Preserve representative sequences by keeping row names as identifiers,
# rather than merging arbitrary row positions after tax_glom().

sample_cols       <- ids
otu               <- as.matrix(asv_table[, sample_cols, drop = FALSE])
rownames(otu)     <- asv_table$ASV_ID
storage.mode(otu) <- 'integer'
tax_ranks         <- c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species')
tax_mat           <- as.matrix(asv_table[, tax_ranks, drop = FALSE])
rownames(tax_mat) <- asv_table$ASV_ID

ps       <- phyloseq::phyloseq(phyloseq::otu_table(otu, taxa_are_rows = TRUE),
                         phyloseq::tax_table(tax_mat))
ps_genus <- phyloseq::tax_glom(ps, taxrank = 'Genus', NArm = FALSE)

# Match each glommed feature to the original representative ASV sequence.
# phyloseq::tax_glom retains a representative taxa_name in the clustered table.

rep_ids <- phyloseq::taxa_names(ps_genus)
rep_idx <- match(rep_ids, asv_table$ASV_ID)
if (anyNA(rep_idx)) stop('Genus-cluster IDs no longer match ASV representative IDs.')
rep_seq <- asv_table$seq[rep_idx]
agg_otu <- as(phyloseq::otu_table(ps_genus), 'matrix')
if (!phyloseq::taxa_are_rows(ps_genus)) agg_otu <- t(agg_otu)
agg_tax <- as(phyloseq::tax_table(ps_genus), 'matrix')
agg_tax <- agg_tax[rownames(agg_otu), , drop = FALSE]
if (!identical(rownames(agg_otu), rep_ids))
  stop('Unexpected tax_glom feature ordering.')

# ---- Final filtering and output ---------------------------------------------

sequence_lengths <- nchar(rep_seq)
keep <- !is.na(agg_tax[, 'Kingdom']) & agg_tax[, 'Kingdom'] == 'Bacteria' &
        (is.na(agg_tax[, 'Family']) |  agg_tax[, 'Family'] != 'Mitochondria') &
        (is.na(agg_tax[, 'Order']) |   agg_tax[, 'Order'] != 'Chloroplast') &
        (is.na(agg_tax[, 'Genus']) |  !agg_tax[, 'Genus'] %in% exclude_genera) &
        sequence_lengths >= min_length & sequence_lengths <= max_length
if (file.exists(contaminants_file)) {
  contaminants <- utils::read.csv(contaminants_file, stringsAsFactors = FALSE)
  if (!'seq' %in% names(contaminants)) stop('Contaminant file must contain column seq.')
  keep <- keep & !(rep_seq %in% contaminants$seq)
}
if (!any(keep)) stop('All genus clusters excluded during filtering.')

# The final analysis table includes only experimental samples from data/meta.csv.
if (require_metadata) {
  metadata <- utils::read.csv(metadata_file, stringsAsFactors = FALSE)
  if (!'Code' %in% names(metadata)) stop('Metadata must contain Code.')
  target_samples <- trimws(as.character(metadata$Code))
  if (anyNA(target_samples) || anyDuplicated(target_samples))
    stop('Duplicate/missing Code values in metadata.')
  missing <- setdiff(target_samples, colnames(agg_otu))
  if (length(missing)) stop('Samples in metadata missing from FASTQs: ', paste(missing, collapse = ', '))
} else {
  target_samples <- ids
}

final_tax       <- as.data.frame(agg_tax[keep, tax_ranks, drop = FALSE],
                                 stringsAsFactors = FALSE)
final_tax$seq   <- rep_seq[keep]
final_tax$taxon <- apply(final_tax[, tax_ranks, drop = FALSE], 1, function(x)
  paste(ifelse(is.na(x), 'NA', x), collapse = '_'))
final_counts    <- agg_otu[keep, target_samples, drop = FALSE]

# Keep exact column names expected by downstream scripts, including 'Code' IDs.
final <- cbind(final_tax[, c('Kingdom', 'Phylum', 'Class', 'Order',
                             'Family', 'Genus', 'Species', 'taxon', 'seq'), drop = FALSE],
               as.data.frame(final_counts, check.names = FALSE))

# Stable, unique identifiers per processed table (NOT guaranteed across reruns).
rownames(final) <- paste0('ASV', seq_len(nrow(final)))
utils::write.csv(final, final_file, row.names = TRUE, na = '')

# Representative FASTA with exactly the same identifiers.
fasta <- data.frame(ASV_ID = rownames(final), seq = final$seq)
writeFasta(fasta, file.path(output_dir, 'final_genus_representatives.fasta'))

# Diagnostics for detecting unexpected changes across reruns.
summary <- data.frame(Stage    = c('Nonchim_ASVs', 'Genus_clusters', 'Final_genus_clusters'),
                      Features = c(nrow(asv_table), nrow(agg_otu), nrow(final)))
utils::write.csv(summary, file.path(output_dir, 'feature_counts.csv'), 
                 row.names = FALSE)
utils::write.csv(data.frame(Package = c('R', required_packages),
                            Version = c(as.character(getRversion()),
                                        vapply(required_packages, function(p)
                                          as.character(utils::packageVersion(p)), 
                                          character(1)))),
                 file.path(output_dir, 'package_versions.csv'), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(output_dir, 'sessionInfo.txt'))

message('Saved ', final_file, ' with ', nrow(final), ' genus-level taxa and ',
        length(target_samples), ' experimental samples.')
