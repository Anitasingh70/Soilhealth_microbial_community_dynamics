# ##############################################################################

#  Anita's sequences (16S, ITS, 18S)

# ##############################################################################
# by Claire Moulton-Brown

#******************************
rm(list=ls())                              #clear environment
load("rdata_files/dada2_anita_pretreatment.RData") #load rdata
save.image("rdata_files/dada2_anita_pretreatment.RData")
#******************************


###############################################################################
# Setup
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("dada2", version = "3.22")

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("DECIPHER")
BiocManager::install("phyloseq")

library(dada2); packageVersion("dada2") #1.38
library(Biostrings)
library(ShortRead)
library(beepr)
library(tidyverse)
library(stringr)
library(DECIPHER)
library(phangorn)
library(phyloseq)
library(gridExtra)                  # for grid.arrange


#source the function files you need for this.
source("functions/thdada2.R")       #all dada2 steps
source("functions/taxonomy.R")      #assigning taxonomy and creating outputs
source("functions/allthedata_to_fasta.R")    #write FASTA file from seqs in df

set.seed(100) # Initialize random number generator for reproducibility



###############################################################################
# Input sequence files

path <- "/Users/cmoulton/Documents/Anita/pretreatment_seqs/"
list.files(path)

# Read in names of FASTQ files
fnFs <- sort(list.files(path, pattern="_R1_001.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_R2_001.fastq.gz", full.names = TRUE))

# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1) #needed for sorting files

names(fnFs) <- sample.names
names(fnRs) <- sample.names

###############################################################################
# Visualise quality (and decide truncation length)
length(fnFs)
file.exists(fnFs[1])

for (i in 1:5) {
  print(paste("Processing file:", fnFs[i]))
  plotQualityProfile(fnFs[i])
  print(plotQualityProfile(fnFs[i]))
  file_name = paste("figures/quality plots/F quality plot_", i, ".tiff", sep="")
  tiff(file_name)
  print(plotQualityProfile(fnFs[i]))
  dev.off()
}

for (i in 1:5) {
  print(paste("Processing file:", fnRs[i]))
  plotQualityProfile(fnRs[i])
  print(plotQualityProfile(fnRs[i]))
  file_name = paste("figures/quality plots/R quality plot_", i, ".tiff", sep="")
  tiff(file_name)
  print(plotQualityProfile(fnRs[i]))
  dev.off()
}

###############################################################################
# Filter and trim to remove Ns

fnFs.filtN <- file.path(path, "filtN", paste0(sample.names, "_F_filtN.fastq.gz")) #note compressed file format
fnRs.filtN <- file.path(path, "filtN", paste0(sample.names, "_R_filtN.fastq.gz"))

names(fnFs.filtN) = sample.names
names(fnRs.filtN) = sample.names

filterAndTrim(fnFs, fnFs.filtN, 
              fnRs, fnRs.filtN,
              maxN = 0, multithread = TRUE) 

beep(sound = 1)

save.image("rdata_files/dada2_anita_pretreatment.RData")

###############################################################################

#************************************************
# PRE-CUTADAPT ROUTINE FOR ALL PRIMERS...
#************************************************

#input primer sequences:
p341 <- "CCTAYGGGRBGCASCAG"
p785R <- "GACTACHVGGGTATCTAATCC"

indexf <- "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGCCTACGGGNGGCWGCAG"      #ILL_HP-16S-F
indexr <- "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGGACTACHVGGGTATCTAATCC" #ILL_HP-16S-R


#get all four orients for each primer
allOrients <- function(primer) {
  require(Biostrings)
  dna <- DNAString(primer)
  orients <- c(Forward = dna, 
               Complement = Biostrings::complement(dna), 
               Reverse = Biostrings::reverse(dna), 
               RevComp = Biostrings::reverseComplement(dna))
  return(sapply(orients, toString))  # Convert back to character vector
}

p341.orients <- allOrients(p341)
p785R.orients <- allOrients(p785R)

indexf.orients <- allOrients(indexf)
indexr.orients <- allOrients(indexr)

#count how many times the primer appears in the sequences

primerHits <- function(primer, fn) {
  # Counts number of reads in which the primer is found
  nhits <- vcountPattern(primer, sread(readFastq(fn)), fixed = FALSE)
  return(sum(nhits > 0))
}

# checking for primer 341F and 785RR
rbind(FWD.ForwardReads = sapply(p341.orients,  primerHits, fn = fnFs.filtN[[1]]), 
      FWD.ReverseReads = sapply(p341.orients,  primerHits, fn = fnRs.filtN[[1]]), 
      REV.ForwardReads = sapply(p785R.orients, primerHits, fn = fnFs.filtN[[1]]), 
      REV.ReverseReads = sapply(p785R.orients, primerHits, fn = fnRs.filtN[[1]]))

#                  Forward Complement Reverse RevComp
# FWD.ForwardReads  350917          0       0       1
# FWD.ReverseReads      80          0       0    0851
# REV.ForwardReads     235          0       0    3890
# REV.ReverseReads 1407711          0       0       0

# Checking for novogene seq indexes (ILL_HP-16S-F TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGCCTACGGGNGGCWGCAG
# ILL_HP-16S-R GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGGACTACHVGGGTATCTAATCC)
rbind(FWD.ForwardReads = sapply(indexf.orients, primerHits, fn = fnFs.filtN[[1]]), 
      FWD.ReverseReads = sapply(indexf.orients, primerHits, fn = fnRs.filtN[[1]]), 
      REV.ForwardReads = sapply(indexr.orients, primerHits, fn = fnFs.filtN[[1]]), 
      REV.ReverseReads = sapply(indexr.orients, primerHits, fn = fnRs.filtN[[1]]))

# Forward Complement Reverse RevComp
# FWD.ForwardReads       0          0       0       0
# FWD.ReverseReads       0          0       0    3459
# REV.ForwardReads       0          0       0       0
# REV.ReverseReads       0          0       0       0
# forward index found in reverse reads

save.image("rdata_files/dada2_anita_pretreatment.RData")

#pre-cutadapt checking complete

###############################################################################

#************************************************
# CUTADAPT STEP
#************************************************
#for sorting by primer and removing primer seq
#ensure cutadapt is loaded (I use miniconda and can only get it to run on a mac)

#load cutadapt
cutadapt <- "/Users/cmoulton/miniconda3/envs/cutadaptenv/bin/cutadapt" 

#check cutadapt can be called by checking the version number
system2(cutadapt, args = "--version") #4.3

#*******16s CUTADAPT PART (1 of 3) *****************************************
#*
#make the folder in "path" called cutadapt and store this path as a new variable
path.cut <- file.path(path, "cutadapt.16s")
if(!dir.exists(path.cut)) dir.create(path.cut)

fnFs16s.cut <- file.path(path.cut, basename(fnFs)) 
fnRs16s.cut <- file.path(path.cut, basename(fnRs))

fnFs.uncut <- file.path(path.cut, paste0(sample.names, "_F_uncut.fastq.gz"))
fnRs.uncut <- file.path(path.cut, paste0(sample.names, "_R_uncut.fastq.gz"))

#reverse complement 16s primers
FWD16s.RC <- dada2:::rc(p341)
REV16s.RC <- dada2:::rc(p785R)

# define the flags for cutadapt
R1.flags <- paste("-g", p341, "-a", REV16s.RC)
R2.flags <- paste("-G", p785R, "-A", FWD16s.RC) 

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
                   "--untrimmed-o", fnFs.uncut[i],  #output for untrimmed R1
                   "--untrimmed-p", fnRs.uncut[i])) #output for untrimmed R2
}

#check how many times the primer appears in the cut sequences
rbind(FWD.ForwardReads = sapply(p341.orients,  primerHits, fn = fnFs16s.cut[[1]]), 
      FWD.ReverseReads = sapply(p341.orients,  primerHits, fn = fnRs16s.cut[[1]]), 
      REV.ForwardReads = sapply(p785R.orients, primerHits, fn = fnFs16s.cut[[1]]), 
      REV.ReverseReads = sapply(p785R.orients, primerHits, fn = fnRs16s.cut[[1]]))

# Forward Complement Reverse RevComp
# FWD.ForwardReads       0          0       0       0
# FWD.ReverseReads       0          0       0       0
# REV.ForwardReads       0          0       0       0
# REV.ReverseReads       0          0       0       0

#get cut 16s files back into R
path.cut <- "/Users/cmoulton/Documents/Anita/pretreatment_seqs/cutadapt.16s"
list.files(path.cut)

# Read in names of FASTQ files
cutFs16s <- sort(list.files(path.cut, pattern="_R1_001.fastq.gz", full.names = TRUE))
cutRs16s <- sort(list.files(path.cut, pattern="_R2_001.fastq.gz", full.names = TRUE))

#*******16s CUTADAPT PART END *********************************************

save.image("rdata_files/dada2_anita_pretreatment.RData")
#no more cutadapt! Yay!

################################################################################
# 1. Dada2

#**********************************************
#* 16S dada2
#**********************************************
#move cutadapt object back into dada2 using one of the two options

#option 1: directly (i.e. if you did the cutadapt bit)
fnFs <-  cutFs16s
fnRs <-  cutRs16s

# # #option 2: read in from cutadapt folder (i.e. if you didn't do the cutadapt bit)
# path.cut.16s <- "/Users/cmoulton/Documents/Anita/pretreatment_seqs_cutadapt.16s"
# fnFs  <- sort(list.files(path.cut.16s, pattern="_R1_001.fastq.gz", full.names = T))
# fnRs  <- sort(list.files(path.cut.16s, pattern="_R2_001.fastq.gz", full.names = T))

## SLOW step ahead!
#make sure you have thdada2 function loaded!!!
Sys.time()
x16s.asv <-  thdada2(fnFs, fnRs, subname = "x16s")
Sys.time()
save.image("rdata_files/dada2_anita_pretreatment.RData")

#assign taxonomy
#ensure 'taxonomy' function and ref files are loaded
#most up to date SILVA file for 16S bacteria
taxa.x16s <- assignTaxonomy(x16s.asv, 
                            "ref_files/silva_nr99_v138.2_toSpecies_trainset.fa.gz", 
                            multithread = TRUE)
save.image("rdata_files/dada2_anita_pretreatment.RData")
# taxa.x16s <- addSpecies(taxa.x16s,
#                         "ref_files/silva_v138.2_assignSpecies.fa.gz")

x16s.final <-  taxonomy(taxa = taxa.x16s,
                        subname = "x16s",
                        seqtab.nochim = x16s.asv)
beep(sound = 1)
Sys.time()
save.image("rdata_files/dada2_anita_pretreatment.RData")

write.csv(clust_x16s_allthedata, 
          "output_files/2_clustered_output/clust_x16s_allthedata_pretreatment.csv")



###############################################################################

# 2. Clustering ASVs by Genus using tax_glom #now BEFORE  filtering

nproc <- 6 # set to number of cpus/processors to use for the clustering
# ----------------------------------------------------
#**********************************************
#* 16S clustering
#**********************************************

# extract parts of 'allthedata' file to combine into a phyloseq object
# read in filtered 'allthedata' file
x16s_allthedata  <- read.csv("x16s_allthedata.csv",
                             row.names = 1)

# get asv table 
x16s_asv_mat     <- within(x16s_allthedata, 
                           rm("seq",  "Kingdom", "Phylum", "Class",  
                              "Order", "Family", "Genus", "Species",
                              "taxon", #"rank"
                              )) %>% 
  as.matrix %>%  
  t()

# get taxonomy table
x16s_tax_mat     <- x16s_allthedata %>% 
  subset(select = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", 
                    "Species", "taxon")) %>% 
  as.matrix()

# read in metadata
x16s_meta        <- read.csv("data_processed/anita_meta_pretreatment.csv",
                             row.names = 1)

# get seq files by making a FASTA file of ASVs and reading it it 
allthedata_to_fasta('x16s_allthedata.csv',
                    'x16s_allthedata.fasta')
x16s_dna <- readDNAStringSet("x16s_allthedata.fasta")

# transform into phyloseq object
OTU              <-  otu_table(x16s_asv_mat, taxa_are_rows = F)
TAX              <-  tax_table(x16s_tax_mat)
samples          <-  sample_data(x16s_meta)
physeq           <-  refseq(x16s_dna)

x16s             <- phyloseq(OTU, TAX, samples, physeq)
x16s

# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 58538 taxa and 5 samples ]
# sample_data() Sample Data:       [ 5 samples by 2 sample variables ]
# tax_table()   Taxonomy Table:    [ 58538 taxa by 8 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 58538 reference sequences ]

rm(physeq, samples, x16s_asv_mat, x16s_dna, x16s_meta, x16s_tax_mat,
   OTU, TAX)

save.image("rdata_files/dada2_anita_initial_dada2_output_16s_pretreatment_ps.RData")
#load("rdata_files/dada2_anita_initial_dada2_output_16s_pretreatment_ps.RData")

# 58538 x16s ASVs
# 1673 x16s OTUs
clust_x16s <- tax_glom(x16s, taxrank="Genus", NArm=F)
clust_x16s

save.image("rdata_files/clust_x16s_pretreatment_ps.RData")
#load("rdata_files/clust_x16s_pretreatment_ps.RData")

# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 1673 taxa and 5 samples ]
# sample_data() Sample Data:       [ 5 samples by 2 sample variables ]
# tax_table()   Taxonomy Table:    [ 1673 taxa by 8 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 1673 reference sequences ]


#-------------------------------------------------------------------------------
# 3. filter

# ----------------------------------------------------
#**********************************************
#* 16S filtering
#**********************************************
# get clustered otu table out of phyloseq
clust_x16s_otu <- data.frame(clust_x16s@otu_table) %>% t()
# select just the taxa, sequences and asv names from the allthedata file
taxa_seq       <- x16s_allthedata %>% 
  subset(select = c('seq',"Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "taxon"))
# make a new all the data file for the clustered seqs by merging the taxa_seq file with the clustered otu table
clust_x16s_allthedata <- merge(taxa_seq, clust_x16s_otu, by='row.names')
# make the rownames of the clust_x16s_allthe data df, the ASV names
rownames(clust_x16s_allthedata) <- clust_x16s_allthedata$Row.names
clust_x16s_allthedata<- within(clust_x16s_allthedata, rm("Row.names"))

write.csv(clust_x16s_allthedata, 
          "output_files/2_clustered_output/clust_x16s_allthedata_pretreatment.csv")


#----------------------------------------------
# checking sequence length

clust_x16s_allthedata$seq_len   <- nchar(clust_x16s_allthedata$seq) #add sequence length variable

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

Mode(clust_x16s_allthedata$seq_len) #402bp (should be ~470 with these primers)

#----------------------------------------------
# Filtering step

#filter out sequences not registered as bacteria
#remove mitochondria and chloroplast seqs
#remove the Thermus
#remove contaminants
#allow 397-407bp (ie. 5bp lower/higher)
filt_clust_x16s_allthedata <- clust_x16s_allthedata %>% 
  subset(Kingdom=="Bacteria") %>% 
  subset(Family!="Mitochondria"|is.na(Family)) %>% 
  subset(Order!="Chloroplast"|is.na(Order)) %>% 
  subset(seq_len > 396) %>% 
  subset(seq_len < 408)


#plot distribution of seq length
ggplot(filt_clust_x16s_allthedata, aes(x = seq_len))+
  geom_histogram()+
  xlab("Sequence length (bp)")+
  theme_classic()

write.csv(filt_clust_x16s_allthedata, 
          "output_files/3_filt_clust_output/clust_x16s_allthedata_pretreatment.csv")

#-------------------------------------------------------------------------------
# 4. normalise read depth

# ----------------------------------------------------
#**********************************************
#* 16S normalised to median sequencing depth
#**********************************************
#*
#*# extract parts of 'allthedata' file to combine into a phyloseq object
# read in filtered 'allthedata' file
x16s_allthedata  <- filt_clust_x16s_allthedata

# get asv table 
x16s_asv_mat     <- within(x16s_allthedata, 
                           rm("seq",  "Kingdom", "Phylum", "Class",  
                              "Order", "Family", "Genus", "Species",
                              "taxon"
                           )) %>% 
  as.matrix %>%  
  t()

# get taxonomy table
x16s_tax_mat     <- x16s_allthedata %>% 
  subset(select = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", 
                    "Species", "taxon")) %>% 
  as.matrix()

# read in metadata
x16s_meta        <- read.csv("data_processed/anita_meta_pretreatment.csv",
                             row.names = 1)

# get seq files by making a FASTA file of ASVs and reading it it 
allthedata_to_fasta('x16s_allthedata.csv',
                    'x16s_allthedata_clust_filt.fasta')
x16s_dna <- readDNAStringSet("x16s_allthedata_clust_filt.fasta")

# transform into phyloseq object
OTU              <-  otu_table(x16s_asv_mat, taxa_are_rows = F)
TAX              <-  tax_table(x16s_tax_mat)
samples          <-  sample_data(x16s_meta)
physeq           <-  refseq(x16s_dna)

x16s             <- phyloseq(OTU, TAX, samples, physeq)
x16s

# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 58538 taxa and 5 samples ]
# sample_data() Sample Data:       [ 5 samples by 2 sample variables ]
# tax_table()   Taxonomy Table:    [ 58538 taxa by 8 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 58538 reference sequences ]

# calculate median read depth
med_depth <- median(sample_sums(x16s))

# normalise counts to the median depth
ps_norm <- transform_sample_counts(
  x16s,
  function(x) round(x * med_depth / sum(x))
)

ps_norm

# get clustered otu table out of phyloseq
ps_norm_otu <- data.frame(ps_norm@otu_table) %>% t()
# select just the taxa, sequences and asv names from the allthedata file
taxa_seq       <- x16s_allthedata %>% 
  subset(select = c('seq',"Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "taxon"))
# make a new all the data file for the clustered seqs by merging the taxa_seq file with the clustered otu table
norm_filt_clust_x16s_allthedata <- merge(taxa_seq, ps_norm_otu, by='row.names')
# make the rownames of the clust_x16s_allthe data df, the ASV names
rownames(norm_filt_clust_x16s_allthedata) <- norm_filt_clust_x16s_allthedata$Row.names
norm_filt_clust_x16s_allthedata<- within(norm_filt_clust_x16s_allthedata, rm("Row.names"))

write.csv(clust_x16s_allthedata, 
          "output_files/4_norm_filt_clust_output/norm_filt_clust_x16s_allthedata_pretreatment.csv")

