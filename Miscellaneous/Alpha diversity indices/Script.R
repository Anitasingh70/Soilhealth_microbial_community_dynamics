> ###Prepare the data for microtable object
> # Load libraries
> library(dplyr)
> library(readr)
> # ------------------------------
> # 1. Read your files
> # ------------------------------
> # Adjust paths as needed
> asv <- read.csv("/home/student7/Documents/AnitaSingh/OTU.csv", 
+                 row.names = 1, check.names = FALSE)
> meta <- read.csv("/home/student7/Documents/AnitaSingh/metadata.csv", 
+                  row.names = 1, check.names = FALSE)
> tax <- read.csv("/home/student7/Documents/AnitaSingh/ASV plus taxonomy.csv", 
+                 row.names = 1, check.names = FALSE)
> # ------------------------------
> # 2. Quick check: dimensions
> # ------------------------------
> cat("ASV table:", dim(asv), "\n")   # rows = taxa, cols = samples
ASV table: 1505 36 
> cat("Metadata:", dim(meta), "\n")   # rows = samples
Metadata: 36 3 
> cat("Taxonomy:", dim(tax), "\n")    # rows = taxa
Taxonomy: 1505 42 
> # ------------------------------
> # 3. Preview first rows
> # ------------------------------
> head(asv[,1:6])   # first 6 samples
         T1R1 T1R2 T1R3 T1R4 T2R1 T2R2
ASV38580 2082 1394 1976 1658 1704 1968
ASV33858 1638 1344 1918 1230 1208 1484
ASV13493 1068 1004 1262 1208 1200 1396
ASV32234  816  408  658  894  728  768
ASV18853  812  670  834  606  660  824
ASV2729   718  478  694  692  566  732
> head(meta)
     Soiltype Treatment Replicate
T1R1        C         R         1
T1R2        C         R         2
T1R3        C         R         3
T1R4        C         R         4
T2R1        C         V         1
T2R2        C         V         2
> head(tax)
          Kingdom          Phylum               Class                  Order                  Family
ASV38580 Bacteria       Bacillota             Bacilli             Bacillales             Bacillaceae
ASV33858 Bacteria  Actinomycetota       Rubrobacteria        Rubrobacterales       Rubrobacteriaceae
ASV13493 Bacteria Acidobacteriota    Vicinamibacteria     Vicinamibacterales     Vicinamibacteraceae
ASV32234 Bacteria  Actinomycetota     Thermoleophilia             Gaiellales Gaiellales_Unclassified
ASV18853 Bacteria  Pseudomonadota Alphaproteobacteria       Hyphomicrobiales        Beijerinckiaceae
ASV2729  Bacteria  Actinomycetota           MB-A2-108 MB-A2-108_Unclassified  MB-A2-108_Unclassified
                                    Genus T1R1 T1R2 T1R3 T1R4 T2R1 T2R2 T2R3 T2R4 T3R1 T3R2 T3R3 T3R4
ASV38580                         Bacillus 2082 1394 1976 1658 1704 1968 2390 1112 2120 2206 1588 1122
ASV33858                      Rubrobacter 1638 1344 1918 1230 1208 1484 2120  712 1920 2050 1368 1298
ASV13493 Vicinamibacteraceae_Unclassified 1068 1004 1262 1208 1200 1396 1638  910 1546 1502  896  614
ASV32234          Gaiellales_Unclassified  816  408  658  894  728  768  652  410  790  946  482 1032
ASV18853                       Microvirga  812  670  834  606  660  824  888  484  898 1778  796  626
ASV2729            MB-A2-108_Unclassified  718  478  694  692  566  732  770  390 1004  968  638 1076
         T4R1 T4R2 T4R3 T4R4 T5R1 T5R2 T5R3 T5R4 T6R1 T6R2 T6R3 T6R4 T7R1 T7R2 T7R3 T7R4 T8R1 T8R2
ASV38580 1476 1096 1962 1012 1586 1486 1452 1116 1724 1644 2490 2334 1834 1790 1758 2386 2144 2392
ASV33858 1024  478  900  378  932 1250  732  244  898  592  630  772 1706 1880 1398 2256 2612 1554
ASV13493 2462 1484 1772  862 1110 1328 1398  620 1746 1006  914 1448 1658 1412 1078 2090 2198 1388
ASV32234  702  614 1192  760 1148 1672 1260  668  556  996 1832 1760  770  508  864  726  794  606
ASV18853  810  430  646  352  708  970  708  464  672 1126  768 1304 1822 2262 1938 2396 1972 1406
ASV2729   804  668 1156  742 1004 1366 1194  584  676 1176 1762 1414  620  502  804  914  910  518
         T8R3 T8R4 T9R1 T9R2 T9R3 T9R4
ASV38580 1654 1980 3480 1898 1528 2280
ASV33858 1088 1864 1786 1704 1470 1954
ASV13493 1832 1426 1590 1400 1314 2566
ASV32234 1034 1010  462  454  840  834
ASV18853 1284 2028 1138 1522 1150 1670
ASV2729   674  772  446  502  924  992
> # ------------------------------
> # 4. Check sample names match
> # ------------------------------
> cat("Samples in ASV not in metadata:\n")
Samples in ASV not in metadata:
> print(setdiff(colnames(asv), rownames(meta)))
character(0)
> cat("Samples in metadata not in ASV:\n")
Samples in metadata not in ASV:
> print(setdiff(rownames(meta), colnames(asv)))
character(0)
> # ------------------------------
> # 5. Check taxonomy alignment
> # ------------------------------
> cat("Taxa in ASV not in taxonomy:\n")
Taxa in ASV not in taxonomy:
> print(setdiff(rownames(asv), rownames(tax)))
character(0)
> cat("Taxa in taxonomy not in ASV:\n")
Taxa in taxonomy not in ASV:
> print(setdiff(rownames(tax), rownames(asv)))
character(0)
> # Load libraries
> library(microeco)
> library(ggplot2)
> # ------------------------------
> # 1. Clean metadata column names
> # ------------------------------
> colnames(meta) <- gsub(" ", "_", colnames(meta))   # replace spaces with "_"
> print(colnames(meta))  # check new names (should be Soil_type, Treatment, Replicate)
[1] "Soiltype"  "Treatment" "Replicate"
> # ------------------------------
> # 2. Create microtable object
> # ------------------------------
> mt <- microtable$new(
+   otu_table = asv,
+   tax_table = tax,
+   sample_table = meta
+ )
17 taxa with 0 abundance are removed from the otu_table ...
> mt$tidy_dataset()   # clean dataset
> mt$cal_abund()   # <-- this ensures relative abundances are stored
The result is stored in object$taxa_abund ...
> names(mt$taxa_abund)
 [1] "Kingdom" "Phylum"  "Class"   "Order"   "Family"  "Genus"   "T1R1"    "T1R2"    "T1R3"   
[10] "T1R4"    "T2R1"    "T2R2"    "T2R3"    "T2R4"    "T3R1"    "T3R2"    "T3R3"    "T3R4"   
[19] "T4R1"    "T4R2"    "T4R3"    "T4R4"    "T5R1"    "T5R2"    "T5R3"    "T5R4"    "T6R1"   
[28] "T6R2"    "T6R3"    "T6R4"    "T7R1"    "T7R2"    "T7R3"    "T7R4"    "T8R1"    "T8R2"   
[37] "T8R3"    "T8R4"    "T9R1"    "T9R2"    "T9R3"    "T9R4"   
> ##For alpha diversity
> library(microeco)
> library(ggplot2)
> # --------------------------------
> # 1. Calculate alpha diversity
> # --------------------------------
> t_alpha <- trans_alpha$new(dataset = mt)
The alpha_diversity in dataset not found! Calculate it automatically ...
The result is stored in object$alpha_diversity ...
The transformed diversity data is stored in object$data_alpha ...
> # 1. Calculate alpha diversity indices
> mt$cal_alphadiv()
The result is stored in object$alpha_diversity ...
> # 2. Inspect what was calculated
> head(mt$alpha_diversity)
     Observed Chao1 se.chao1 ACE   se.ACE  Shannon   Simpson InvSimpson    Fisher    Pielou Coverage
T1R1      577   577        0 577 11.71587 5.202483 0.9886481   88.09060  95.23593 0.8182781        1
T1R2      479   479        0 479 10.77750 5.053762 0.9871058   77.55440  81.80333 0.8188605        1
T1R3      553   553        0 553 11.39144 5.136814 0.9879810   83.20133  90.26666 0.8133845        1
T1R4      512   512        0 512 10.48809 5.243198 0.9900992  101.00207  82.71209 0.8404818        1
T2R1      607   607        0 607 11.59489 5.366079 0.9911420  112.89207  99.39831 0.8373340        1
T2R2      657   657        0 657 12.55066 5.282848 0.9898279   98.30808 108.71028 0.8142887        1
> # 3. Now create trans_alpha object (uses mt$alpha_diversity internally)
> t_alpha <- trans_alpha$new(dataset = mt)
The transformed diversity data is stored in object$data_alpha ...
> # 4. Check the stored results (long-format, ready for plotting)
> head(t_alpha$data_alpha)
  Sample  Measure Value Soiltype Treatment Replicate
1   T1R1 Observed   577        C         R         1
2   T1R2 Observed   479        C         R         2
3   T1R3 Observed   553        C         R         3
4   T1R4 Observed   512        C         R         4
5   T2R1 Observed   607        C         V         1
6   T2R2 Observed   657        C         V         2
> # Save the full alpha diversity table
> write.csv(
+   mt$alpha_diversity,
+   file = "alpha_diversity1_indices.csv",
+   row.names = TRUE
+ )
> unique(t_alpha$data_alpha$Measure)
[1] Observed   Chao1      ACE        Shannon    Simpson    InvSimpson Fisher     Pielou     Coverage  
Levels: Observed Chao1 ACE Shannon Simpson InvSimpson Fisher Pielou Coverage
