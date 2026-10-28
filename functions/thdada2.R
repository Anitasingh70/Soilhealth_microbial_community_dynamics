thdada2 <- function(fnFs, fnRs, subname){
# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
#NEED TO REDO THIS BECAUSE WE HAVE A NEW fnFS/Rs objects NB  removed because I have a setup outside the function for this
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1) #resets to base sample name
sample.names = paste(sample.names,subname, sep = "_") #adds subname specified in function to all aoutput files

#no plots in the function - you can get them from the mainscript if you want
# Place filtered files in filtered/ subdirectory THIS TAKES A WHILEY< DON"T PANIC
filtFs = file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs = file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) = sample.names
names(filtRs) = sample.names

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     maxN=0, maxEE=c(2,2),
                     truncQ=2, rm.phix=TRUE,
                     compress=TRUE, multithread=TRUE)

write.csv(out, file = paste(subname,"out.csv", sep="_"))

#checks for and deals with files with no reads
exists <- file.exists(filtFs) & file.exists(filtRs)
filtFs <- filtFs[exists]
filtRs <- filtRs[exists]
names(filtFs) <- sample.names[exists]
names(filtFs) <- sample.names[exists]

#error check 
errF = learnErrors(filtFs, multithread = TRUE)
errR = learnErrors(filtRs, multithread = TRUE)

#This is the actual ASV calling bit. 
dadaFs <- dada(filtFs, err=errF, multithread=FALSE)
dadaRs <- dada(filtRs, err=errR, multithread=FALSE)
print(dadaFs)

mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
# Inspect the merger data.frame from the first sample
head(mergers[[1]])

seqtab <- makeSequenceTable(mergers)
dim(seqtab)
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
write.csv(seqtab.nochim, file = paste(subname,"seqtabnochim.csv", sep="_"))
dim(seqtab.nochim)


#ASV length variation
table = table(nchar(getSequences(seqtab)))
write.csv(table, file = paste(subname,"table.csv", sep="_"))

#track sequences through
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)

write.csv(track, file = paste(subname,"track.csv", sep="_"))
beep(sound = 1)
result = seqtab.nochim
return(seqtab.nochim)#because that's what goes in to taxa
}

