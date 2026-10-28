
taxonomy<- function(taxa, subname, seqtab.nochim){

colnames(taxa)
taxa = as.data.frame(taxa)
taxa$taxon = paste(taxa$Kingdom,"_",taxa$Phylum,"_",taxa$Class,"_",taxa$Order,"_",taxa$Family,"_",taxa$Genus,"_",taxa$Species)

write.csv(taxa, file =paste(subname,"taxonomy.csv",sep="_")) #this then becomes your repset, complete will all taxonomy info and the sequences.


tmp = as.data.frame(t(seqtab.nochim))
tmp$seq = rownames(tmp) #this has to come first to preserve the sequence
rownames(tmp) = NULL   # then remove the rowname
tmp$rank = rownames(tmp) 
taxa$seq = rownames(taxa)

combo = merge(taxa,tmp,by="seq") #this takes each ASV in both tables and pastes them together. 

write.csv(combo, file = paste(subname,"allthedata.csv", sep="_"))
result= combo
return(result)
}