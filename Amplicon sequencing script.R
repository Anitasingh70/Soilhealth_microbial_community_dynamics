# ------------------------------------------
# Step 1: Environment setup
# ------------------------------------------

rm(list = ls())  # Clear environment

# Load required packages (install if missing)
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

if (!requireNamespace("dada2", quietly = TRUE))
  BiocManager::install("dada2")

if (!requireNamespace("Biostrings", quietly = TRUE))
  BiocManager::install("Biostrings")

if (!requireNamespace("ShortRead", quietly = TRUE))
  BiocManager::install("ShortRead")

if (!requireNamespace("beepr", quietly = TRUE))
  install.packages("beepr")

library(dada2)
library(Biostrings)
library(ShortRead)
library(beepr)

# ------------------------------------------
# Step 2: Set path to merged FASTQ files
# ------------------------------------------

# Use the full absolute path to your merged FASTQ directory
path <- "Amplicon sequencing/Raw file/16SRawData"
list.files(path)

# ------------------------------------------
# Step 3: Identify forward and reverse files
# ------------------------------------------

fnFs <- sort(list.files(path, pattern = "_R1_combined\\.fq\\.gz$", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_R2_combined\\.fq\\.gz$", full.names = TRUE))

# Extract sample names
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)

# ------------------------------------------
# Step 4: Filter reads to remove Ns
# ------------------------------------------

# Output directory for filtered files
filtN_dir <- file.path(path, "filtN")
if (!dir.exists(filtN_dir)) dir.create(filtN_dir)

fnFs.filtN <- file.path(filtN_dir, paste0(sample.names, "_R1_filtN.fastq.gz"))
fnRs.filtN <- file.path(filtN_dir, paste0(sample.names, "_R2_filtN.fastq.gz"))

names(fnFs.filtN) <- sample.names
names(fnRs.filtN) <- sample.names

# Perform filtering
filterAndTrim(fnFs, fnFs.filtN,
              fnRs, fnRs.filtN,
              maxN = 0, multithread = TRUE)

beep(sound = 1)

# ------------------------------------------
# Step 5: Primer Sequences (ITS, 18S, 16S)
# ------------------------------------------
FWD16s <- "GTGYCAGCMGCCGCGGTAA"   # 16S: 515f
REV16s <- "GGACTACNVGGGTWTCTAAT" # 16S: 806r

# ------------------------------------------
# Step 6: Primer Orientation Utility
# ------------------------------------------
allOrients <- function(primer) {
  dna <- DNAString(primer)
  orients <- c(Forward = dna,
               Complement = complement(dna),
               Reverse = reverse(dna),
               RevComp = reverseComplement(dna))
  return(sapply(orients, toString))
}

FWD16s.orients <- allOrients(FWD16s)
REV16s.orients <- allOrients(REV16s)

# ------------------------------------------
# Step 7: Primer Hit Count Function
# ------------------------------------------

primerHits <- function(primer, fn) {
  nhits <- vcountPattern(primer, sread(readFastq(fn)), fixed = FALSE)
  return(sum(nhits > 0))
}

# Check hits for 16S primers
rbind(
  FWD.ForwardReads = sapply(FWD16s.orients, primerHits, fn = fnFs.filtN[[1]]),
  FWD.ReverseReads = sapply(FWD16s.orients, primerHits, fn = fnRs.filtN[[1]]),
  REV.ForwardReads = sapply(REV16s.orients, primerHits, fn = fnFs.filtN[[1]]),
  REV.ReverseReads = sapply(REV16s.orients, primerHits, fn = fnRs.filtN[[1]])
)

# To download cutadapt in linux (Do all this steps in Ubuntu terminal)

# Download Miniconda Installer using wget in your terminal
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh

# Verify the download and check if installer is present or not
ls Miniconda3-latest-Linux-x86_64.sh

# Install miniconda by executing the downloaded script
bash Miniconda3-latest-Linux-x86_64.sh

# Follow the prompts and agree to the license, choose an install location (e.g.,~/miniconda3).

# Initialize conda by running the following code,
source ~/.bashrc

# To install cutadapt, create a conda environment,
conda create -n myenv

# To activate the new conda environment,
conda activate myenv

# Use conda to install cutadapt
conda install -c bioconda cutadapt

# Verify installation and check the version of cutadapt
cutadapt –version

# Locate the correct path of cutadapt
which cutadapt

# Update the path in your R script with the correct location
cutadapt <- "/path/to/cutadapt"  # Replace with the correct path
#pre-cutadapt checking complete (Again back to RStudio)

#************************************************
# CUTADAPT STEP
#************************************************

#for sorting by primer and removing primer seq
#ensure cutadapt is loaded 

# Load Cutadapt
cutadapt <- "/path/to/cutadapt" #write the correct path

#check cutadapt can be called by checking the version number
system2(cutadapt, args = "--version") 

#*******16s CUTADAPT PART (1 of 3) *********************************************
#make the folder in "path" called cutadapt and store this path as a new variable
path.cut <- file.path(path, "cutadapt.16s")
if(!dir.exists(path.cut)) dir.create(path.cut)

fnFs16s.cut <- file.path(path.cut, basename(fnFs)) 
fnRs16s.cut <- file.path(path.cut, basename(fnRs))

fnFs.18s <- file.path(path.cut, paste0(sample.names, "_F_18s.fastq.gz"))
fnRs.18s <- file.path(path.cut, paste0(sample.names, "_R_18s.fastq.gz"))

#reverse complement 16s primers
FWD16s.RC <- dada2:::rc(FWD16s)
REV16s.RC <- dada2:::rc(REV16s)

# define the flags for cutadapt
R1.flags <- paste("-g", FWD16s, "-a", REV16s.RC)
R2.flags <- paste("-G", REV16s, "-A", FWD16s.RC) 

#cutadapt function 1
# cut 16s primers
# put untrimmed in _18s folder for next round of cutadapt
for(i in seq_along(fnFs)) {
  system2(cutadapt, 
          args = c(R1.flags,                     #F and rc R 16s primers
                   R2.flags,                     #R and rc F 16s primers
                   "-n 2",                       #no. permitted mismatches
                   "-o", fnFs16s.cut[i],         #output file for R1
                   "-p", fnRs16s.cut[i],         #output file for R2
                   fnFs.filtN[i],                #input file R1
                   fnRs.filtN[i],                #input file R2
                   "--untrimmed-o", fnFs.18s[i],  #output for untrimmed R1
                   "--untrimmed-p", fnRs.18s[i])) #output for untrimmed R2
}

#check how many times the primer appears in the sequences
rbind(FWD.ForwardReads = sapply(FWD16s.orients, primerHits, fn = fnFs.filtN[[1]]), 
      FWD.ReverseReads = sapply(FWD16s.orients, primerHits, fn = fnRs.filtN[[1]]), 
      REV.ForwardReads = sapply(REV16s.orients, primerHits, fn = fnFs.filtN[[1]]), 
      REV.ReverseReads = sapply(REV16s.orients, primerHits, fn = fnRs.filtN[[1]]))


#get cut 16s files back into R
cutFs16s <- sort(list.files(path.cut, pattern = "_1.fq.gz", full.names = TRUE))
cutRs16s <- sort(list.files(path.cut, pattern = "_2.fq.gz", full.names = TRUE))
beep(sound = 9)
#*******16s CUTADAPT PART END **************************************************


#******* ITS CUTADAPT PART (3 of 3) ********************************************

# Define path for ITS cutadapt output
path.cut <- file.path(path, "cutadapt.its")
if(!dir.exists(path.cut)) dir.create(path.cut)

# Use untrimmed reads from 18S cutadapt step as input
fnFs.its <- fnFs.18s  # these were created by --untrimmed-o in the 18S step
fnRs.its <- fnRs.18s  # these were created by --untrimmed-p in the 18S step

# Define output filenames for ITS-trimmed files (clearly named)
fnFsits.cut <- file.path(path.cut, paste0(sample.names, "_R1_ITS_trimmed.fastq.gz"))
fnRsits.cut <- file.path(path.cut, paste0(sample.names, "_R2_ITS_trimmed.fastq.gz"))

# Reverse complement primers
FWDits.RC <- dada2:::rc(FWDits)
REVits.RC <- dada2:::rc(REVits)

# Define cutadapt flags
R1.flags <- paste("-g", FWDits, "-a", REVits.RC)  # Forward and rev-comp reverse primer
R2.flags <- paste("-G", REVits, "-A", FWDits.RC)  # Reverse and rev-comp forward primer

# Run cutadapt to trim ITS primers (final step, discard untrimmed reads)
for(i in seq_along(fnFs)) {
  system2(cutadapt,
          args = c(R1.flags,                   # Forward primer + rc reverse primer
                   R2.flags,                   # Reverse primer + rc forward primer
                   "-n 2",                     # Allow 2 mismatches
                   "-o", fnFsits.cut[i],       # Output R1 file
                   "-p", fnRsits.cut[i],       # Output R2 file
                   fnFs.its[i],                # Input R1 from 18S untrimmed
                   fnRs.its[i],                # Input R2 from 18S untrimmed
                   "--discard-untrimmed"))     # Discard reads that don't match both primers
}

# Confirm no primers remain in output
rbind(
  FWD.ForwardReads  = sapply(FWDits.orients, primerHits, fn = fnFsits.cut[[1]]),
  FWD.ReverseReads  = sapply(FWDits.orients, primerHits, fn = fnRsits.cut[[1]]),
  REV.ForwardReads  = sapply(REVits.orients, primerHits, fn = fnFsits.cut[[1]]),
  REV.ReverseReads  = sapply(REVits.orients, primerHits, fn = fnRsits.cut[[1]])
)

# List ITS-trimmed output files
cutFsits <- sort(list.files(path.cut, pattern = "_R1_ITS_trimmed.fastq.gz", full.names = TRUE))
cutRsits <- sort(list.files(path.cut, pattern = "_R2_ITS_trimmed.fastq.gz", full.names = TRUE))

# Notify when done
beep(sound = 10)

#******* ITS CUTADAPT PART END *************************************************

list.files("/home/anitasingh/Sequencing/X204SC25043729-Z01-F002/01.RawData/cutadapt.16s")
list.files("/home/anitasingh/Sequencing/X204SC25043729-Z01-F002/01.RawData/cutadapt.16s", full.names = TRUE)

# Correct path
path.cut.16s <- "/home/anitasingh/Sequencing/X204SC25043729-Z01-F002/01.RawData/cutadapt.16s"

# Update file lists to match the actual file names
fnFs <- sort(list.files(path.cut.16s, pattern = "_R1_combined.fq.gz", full.names = TRUE))
fnRs <- sort(list.files(path.cut.16s, pattern = "_R2_combined.fq.gz", full.names = TRUE))

# Sanity check
length(fnFs)
length(fnRs)
head(fnFs)

source("/home/anitasingh/Sequencing/functions/thdada2.R")  #or the correct filenme

#******# SLOW step ahead!
#*make sure you have thdada2 function loaded!!!
Sys.time()
x16s.asv = thdada2(fnFs, fnRs, subname = "x16s")
Sys.time()


# #If assigning taxonomy for 16s:
# #assign taxonomy
# #ensure taxonomy function and ref files are loaded
taxa.x16s  <- assignTaxonomy(x16s.asv,
                             "ref_files/16S (SILVA) for bacteria and archaea/silva_nr99_v138.2_toSpecies_trainset.fa.gz",
                             multithread = TRUE)

#taxa.x16s <- addSpecies(taxa.x16s,
                       #"ref_files/16S (SILVA) for bacteria and archaea/silva_v138.2_assignSpecies.fa.gz")

source("/home/anitasingh/Sequencing/functions/taxonomy.R")  # or the correct filename


x16s.final <- taxonomy(taxa = taxa.x16s,
                       subname = "x16s",
                       seqtab.nochim = x16s.asv)


dir.create("rdata_files", showWarnings = FALSE)
save.image("rdata_files/dada2.RData")

#-----------------------------------------
save.image("rdata_files/dada2.RData") 
#save stuff loaded in your environment for easy load next time





allthedata_to_fasta <- function(input_csv, output_fasta) {
  data <- tryCatch(
    read.csv(input_csv, stringsAsFactors = FALSE),
    error = function(e) {
      cat("Error reading CSV:", e$message, "\n")
      return(NULL)
    }
  )
  
  if (is.null(data)) {
    return(NULL)
  }
  
  file_conn <- file(output_fasta, open = "w")
  
  for (i in 1:nrow(data)) {
    asv_name <- data[i, 1]
    sequence <- data[i, 2]
    writeLines(paste0(">", asv_name), file_conn)
    writeLines(sequence, file_conn)
  }
  
  close(file_conn)
}

# Define paths
input_path <- '/home/student7/Sequencing/x16s_allthedata.csv'
output_path <- '/home/student7/Sequencing/output.fasta'

# Call the function
allthedata_to_fasta(input_path, output_path)

allthedata_to_fasta <- function(input_csv, output_fasta) {
  data <- read.csv(input_csv, stringsAsFactors = FALSE)
  
  # Open the output file for writing
  file_conn <- file(output_fasta, open = "w")
  
  for (i in 1:nrow(data)) {
    asv_name <- data[i, 1]
    sequence <- data[i, 2]
    writeLines(paste0(">", asv_name), file_conn)
    writeLines(sequence, file_conn)
  }
  
  # Close the connection
  close(file_conn)
}

# Example usage
# allthedata_to_fasta('input.csv', 'output.fasta')
file.exists("/home/student7/Sequencing/output.fasta")





#***********************************************************
#*             16S clustering and filtering for Anita
#***********************************************************


# Clustering ASVs using tax_glom now BEFORE filtering 
# (can't normalise to spike because it's not in every sample)

library(tidyverse)
library(phyloseq)

source("/home/student7/Sequencing/functions/writeFasta.R") #load function

#-------------------------------------------------------------------------------
# 1. Extract parts of 'allthedata' file to combine into a phyloseq object

# read in filtered 'allthedata' file
x16s_allthedata  <- read.csv("/home/student7/Sequencing/output_files/1_initial_dada2_output/x16s_allthedata.csv",
                             row.names = 1)

# get asv table 
x16s_asv_mat     <- within(x16s_allthedata, 
                           rm("seq",  "Kingdom", "Phylum", "Class", "Order", 
                              "Family", "Genus", "Species","taxon", "rank")) %>% 
  as.matrix %>%  
  t()

# get taxonomy table
x16s_tax_mat     <- x16s_allthedata %>% 
  subset(select = c("Kingdom", "Phylum", "Class", 
                    "Order", "Family", "Genus", "Species", "taxon")) %>% 
  as.matrix()

# read in metadata
x16s_meta        <- read.csv("/home/student7/Sequencing/anita_meta.csv", row.names = 1)


#run function with input file path (all the data) and output file to create (must end in .fasta)
allthedata_to_fasta("/home/student7/Sequencing/output_files/1_initial_dada2_output/x16s_allthedata.csv",
                    '/home/student7/Sequencing/output_files/1_initial_dada2_output/x16s.fasta')
x16s_dna <- readDNAStringSet("/home/student7/Sequencing/output_files/1_initial_dada2_output/x16s.fasta")

# transform into phyloseq object
OTU              <-  otu_table(x16s_asv_mat, taxa_are_rows = F)
TAX              <-  tax_table(x16s_tax_mat)
samples          <-  sample_data(x16s_meta)
physeq           <-  refseq(x16s_dna)

x16s             <- phyloseq(OTU, TAX, samples, physeq)
x16s
#x16s is your phyloseq object

# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 41394 taxa and 37 samples ]
# sample_data() Sample Data:       [ 37 samples by 23 sample variables ]
# tax_table()   Taxonomy Table:    [ 41394 taxa by 8 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 41394 reference sequences ]

#save progress
save.image("rdata_files/dada2_anita_initial_dada2_output_ps.RData")

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("Biostrings")

#run function with input file path (all the data) and output file to create (must end in .fasta)
allthedata_to_fasta("/home/student7/Sequencing/output_files/1_initial_dada2_output/x16s_allthedata.csv",
                    '/home/student7/Sequencing/output_files/1_initial_dada2_output/x16s.fasta')
x16s_dna <- readDNAStringSet("/home/student7/Sequencing/output_files/1_initial_dada2_output/x16s.fasta")

sample_names(OTU)
sample_names(TAX)
sample_names(samples)

# Read the metadata file
metadata <- read.csv("anita_meta.csv", stringsAsFactors = FALSE)

sample_names(samples) <- paste0(sample_names(samples), "_x16s")
x16s <- phyloseq(OTU, TAX, samples, physeq)

# transform into phyloseq object
OTU              <-  otu_table(x16s_asv_mat, taxa_are_rows = F)
TAX              <-  tax_table(x16s_tax_mat)
samples          <-  sample_data(x16s_meta)
physeq           <-  refseq(x16s_dna)

x16s             <- phyloseq(OTU, TAX, samples, physeq)
x16s
#x16s is your phyloseq object

# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 41394 taxa and 37 samples ]
# sample_data() Sample Data:       [ 37 samples by 23 sample variables ]
# tax_table()   Taxonomy Table:    [ 41394 taxa by 8 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 41394 reference sequences ]

#save progress
save.image("rdata_files/dada2_anita_initial_dada2_output_ps.RData")

#-------------------------------------------------------------------------------
# 2. cluster by Genus (taxon name) (slowish)

# 41,394 bacteria ASVs > 1,555 'OTUs'
clust_x16s <- tax_glom(x16s, taxrank="Genus", NArm=F)
clust_x16s

# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 1555 taxa and 37 samples ]
# sample_data() Sample Data:       [ 37 samples by 23 sample variables ]
# tax_table()   Taxonomy Table:    [ 1555 taxa by 8 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 1555 reference sequences ]

save.image("rdata_files/dada2_anita_clust_x16s_ps.RData")

#-------------------------------------------------------------------------------
# 3. filter

# get clustered otu table out of phyloseq
#clust_x16s_otu <- data.frame(otu_table(clust_x16s)) %>% t()
clust_x16s_otu <- data.frame(clust_x16s@otu_table) %>% t()
# select just the taxa, sequences and asv names from the allthedata file
taxa_seq       <- x16s_allthedata %>% 
  subset(select = c('seq',"Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "taxon"))
# make a new all the data file for the clustered seqs by merging the taxa_seq file with the clustered otu table
clust_x16s_allthedata <- merge(taxa_seq, clust_x16s_otu, by='row.names')
rownames(clust_x16s_allthedata) <- clust_x16s_allthedata$Row.names

write.csv(clust_x16s_allthedata, "output_files/2_clustered_output/clust_x16s_allthedata.csv")

#----------------------------------------------
# checking sequence length

clust_x16s_allthedata$seq_len   <- nchar(clust_x16s_allthedata$seq) #add sequence length variable

# Check for Alignment, If sequences directly correspond to indices in taxa_seq, Perform the merge Again, validate and recalculate
rownames(taxa_seq) <- sprintf("X%s", 1:nrow(taxa_seq))
clust_x16s_allthedata <- merge(taxa_seq, clust_x16s_otu, by="row.names", all.x=TRUE)
clust_x16s_allthedata$seq_len <- nchar(clust_x16s_allthedata$seq)
summary(clust_x16s_allthedata$seq_len)

#plot distribution of seq length
ggplot(clust_x16s_allthedata, aes(x = seq_len))+
  geom_histogram()+
  xlab("Sequence length (bp)")+
  theme_classic()

#find mode
Mode <- function(x) {
  ux <- unique(x)
  ux[which.max(tabulate(match(x, ux)))]
}

Mode(clust_x16s_allthedata$seq_len) #253bp

#----------------------------------------------
# Filtering step

#filter out sequences not registered as bacteria
#remove mitochondria and chloroplast seqs
#remove the Thermus
#remove contaminants
#allow 252-254bp (ie. 1bp lower/higher)
filt_clust_x16s_allthedata <- clust_x16s_allthedata %>% 
  subset(Kingdom=="Bacteria") %>% 
  subset(Family!="Mitochondria"|is.na(Family)) %>% 
  subset(Order!="Chloroplast"|is.na(Order)) %>% 
  subset(Genus!="Thermus"|is.na(Genus)) %>% 
  subset(Row.names!="ASV14843") %>% 
  subset(Row.names!="ASV37115") %>% 
  subset(Row.names!="ASV13912") %>%
  subset(Row.names!="ASV15088") %>%
  subset(seq_len > 251) %>% 
  subset(seq_len < 255)

filt_clust_x16s_allthedata<- within(filt_clust_x16s_allthedata, 
                                    rm("Row.names"))

write.csv(filt_clust_x16s_allthedata, 
          "output_files/3_filt_clust_output/clust_x16s_allthedata.csv")

