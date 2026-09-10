 # Taxonomic bar plot at "Class" level
> # ------------------------------
> # Load required libraries
> # ------------------------------
> library(dplyr)
> library(readr)
> library(microeco)
> library(ggplot2)
> # ------------------------------
> # 1. Read input files
> # ------------------------------
> meta <- read.csv("/home/student7/Downloads/soilmetadata (2).csv",
+                  row.names = 1, check.names = FALSE)
> tax <- read.csv("/home/student7/Downloads/ASVtaxonomy relative abundance (2).csv",
+                 row.names = 1, check.names = FALSE)
> head(meta)
      Soiltype Treatment Replicate   pH     EC   ORP       Fe      AP  NitrateN
C_R_1        C         R         1 8.02  247.7 343.6 1.142779 0.00000 238.18182
C_R_2        C         R         2 7.88  229.5 349.1 1.466953 0.00000  72.72727
C_R_3        C         R         3 7.60  463.0 373.4 1.875575 0.00000 230.90909
C_R_4        C         R         4 5.41 1140.0 483.1 1.273538 0.00000 143.63636
C_V_1        C         V         1 9.18   91.4 364.2 1.306228 4.79583  20.00000
C_V_2        C         V         2 9.22  109.1 360.1 6.531141 0.00000  23.63636
      AmmoniaN  Total N       SOC Dehydrogenase Phosphatase Urease
C_R_1 67.03571 20.55000 0.1625545     2.2537879    60.08734 219.55
C_R_2 74.17857 14.20000 0.1894443     2.1401515    63.14410 181.75
C_R_3 75.25000 18.55000 0.1795211     1.6287879    78.42795 186.55
C_R_4 72.03571 17.76667 0.1771733     1.6666667    61.83406 185.65
C_V_1 68.10714 11.05000 0.1394080     1.3446970    73.62445 158.35
C_V_2 68.46429  8.55000 0.1420993     0.9469697    77.55459 186.85
> head(tax)
          Kingdom          Phylum               Class                  Order
ASV38580 Bacteria       Bacillota             Bacilli             Bacillales
ASV33858 Bacteria  Actinomycetota       Rubrobacteria        Rubrobacterales
ASV13493 Bacteria Acidobacteriota    Vicinamibacteria     Vicinamibacterales
ASV32234 Bacteria  Actinomycetota     Thermoleophilia             Gaiellales
ASV18853 Bacteria  Pseudomonadota Alphaproteobacteria       Hyphomicrobiales
ASV2729  Bacteria  Actinomycetota           MB-A2-108 MB-A2-108_Unclassified
                          Family                            Genus      C_R_1
ASV38580             Bacillaceae                         Bacillus 0.05122275
ASV33858       Rubrobacteriaceae                      Rubrobacter 0.04029917
ASV13493     Vicinamibacteraceae Vicinamibacteraceae_Unclassified 0.02627565
ASV32234 Gaiellales_Unclassified          Gaiellales_Unclassified 0.02007578
ASV18853        Beijerinckiaceae                       Microvirga 0.01997737
ASV2729   MB-A2-108_Unclassified           MB-A2-108_Unclassified 0.01766471
              C_R_2      C_R_3      C_R_4      C_V_1      C_V_2      C_V_3       C_V_4
ASV38580 0.04894663 0.04792859 0.04116800 0.03827665 0.04306157 0.05628827 0.024894779
ASV33858 0.04719101 0.04652178 0.03054080 0.02713509 0.03247123 0.04992935 0.015939823
ASV13493 0.03525281 0.03061026 0.02999454 0.02695539 0.03054571 0.03857748 0.020372526
ASV32234 0.01432584 0.01596003 0.02219794 0.01635294 0.01680452 0.01535563 0.009178830
ASV18853 0.02352528 0.02022897 0.01504693 0.01482546 0.01802985 0.02091380 0.010835497
ASV2729  0.01678371 0.01683322 0.01718230 0.01271396 0.01601680 0.01813472 0.008731083
              C_J_1      C_J_2      C_J_3      C_J_4      O_V_1      O_V_2      O_V_3
ASV38580 0.04221258 0.04065460 0.04778239 0.03218773 0.02756405 0.02829263 0.03272400
ASV33858 0.03823026 0.03777966 0.04116266 0.03723679 0.01912303 0.01233931 0.01501101
ASV13493 0.03078332 0.02768051 0.02696034 0.01761432 0.04597744 0.03830864 0.02955501
ASV32234 0.01573016 0.01743393 0.01450322 0.02960583 0.01310973 0.01585007 0.01988125
ASV18853 0.01788061 0.03276695 0.02395138 0.01795857 0.01512662 0.01110021 0.01077457
ASV2729  0.01999124 0.01783937 0.01919721 0.03086809 0.01501457 0.01724405 0.01928081
               O_V_4      O_R_1      O_R_2      O_R_3       O_R_4      O_J_1
ASV38580 0.024877089 0.04048810 0.02909276 0.02571095 0.032570628 0.03484940
ASV33858 0.009292035 0.02379250 0.02447238 0.01296172 0.007121177 0.01815242
ASV13493 0.021189774 0.02833657 0.02599945 0.02475475 0.018094793 0.03529412
ASV32234 0.018682399 0.02930665 0.03273425 0.02231115 0.019495681 0.01123913
ASV18853 0.008652901 0.01807413 0.01899056 0.01253674 0.013541910 0.01358399
ASV2729  0.018239921 0.02563055 0.02674341 0.02114247 0.017044128 0.01366485
              O_J_2      O_J_3      O_J_4      N_J_1       N_J_2      N_J_3      N_J_4
ASV38580 0.03566779 0.04604120 0.03160460 0.03389141 0.032816339 0.03455460 0.03976932
ASV33858 0.01284388 0.01164898 0.01045362 0.03152604 0.034466322 0.02747858 0.03760251
ASV13493 0.02182591 0.01690026 0.01960731 0.03063902 0.025886408 0.02118877 0.03483566
ASV32234 0.02160896 0.03387449 0.02383209 0.01422922 0.009313240 0.01698247 0.01210081
ASV18853 0.02442940 0.01420066 0.01765741 0.03366966 0.041469585 0.03809262 0.03993600
ASV2729  0.02551419 0.03258016 0.01914692 0.01145729 0.009203241 0.01580313 0.01523435
              N_R_1       N_R_2      N_R_3      N_R_4       N_V_1       N_V_2
ASV38580 0.03443181 0.046170476 0.02844955 0.03415560 0.065214947 0.035898018
ASV33858 0.04194771 0.029995368 0.01871409 0.03215456 0.033469510 0.032228779
ASV13493 0.03529903 0.026791229 0.03151123 0.02459893 0.029796484 0.026479044
ASV32234 0.01275133 0.011697035 0.01778527 0.01742280 0.008657846 0.008586776
ASV18853 0.03166956 0.027138666 0.02208538 0.03498361 0.021326037 0.028786503
ASV2729  0.01461425 0.009998456 0.01159311 0.01331723 0.008358008 0.009494629
              N_V_3      N_V_4
ASV38580 0.02866254 0.02967514
ASV33858 0.02757456 0.02543211
ASV13493 0.02464828 0.03339754
ASV32234 0.01575689 0.01085485
ASV18853 0.02157194 0.02173574
ASV2729  0.01733258 0.01291129
> library(dplyr)
> library(dplyr)
> # Remove taxonomy columns except Phylum/Class
> tax_sub <- tax %>%
+   select(Phylum, Class, everything())
> # Extract abundance only
> abundance <- tax_sub %>%
+   select(-(Phylum:Class))
> # Transpose → samples as rows
> asv_mat <- t(as.matrix(abundance))
> asv_mat <- as.data.frame(asv_mat)
> # Add Phylum info back
> abundance$Phylum <- tax$Phylum
> # Sum ASVs within each Phylum
> phyla_abund <- abundance %>%
+   group_by(Phylum) %>%
+   summarise(across(everything(), sum))
Error in `summarise()`:
ℹ In argument: `across(everything(), sum)`.
ℹ In group 1: `Phylum = "Abditibacteriota"`.
Caused by error in `across()`:
! Can't compute column `Kingdom`.
Caused by error:
! invalid 'type' (character) of argument
Run `rlang::last_trace()` to see where the error occurred.
> # Convert to dataframe
> phyla_abund <- as.data.frame(phyla_abund)
Error: object 'phyla_abund' not found
> library(dplyr)
> # Keep Phylum + sample columns only
> abundance <- tax %>%
+   select(Phylum, starts_with("C_"), starts_with("O_"), starts_with("N_"))
> # Transpose → samples as rows
> phyla_mat <- t(as.matrix(phyla_abund))
Error: object 'phyla_abund' not found
> phyla_mat <- as.data.frame(phyla_mat)
Error: object 'phyla_mat' not found
> library(dplyr)
> # Keep Phylum + sample columns only
> abundance <- tax %>%
+   select(Phylum, starts_with("C_"), starts_with("O_"), starts_with("N_"))
> phyla_abund <- abundance %>%
+   group_by(Phylum) %>%
+   summarise(across(where(is.numeric), sum))
> # Set rownames
> phyla_abund <- as.data.frame(phyla_abund)
> rownames(phyla_abund) <- phyla_abund$Phylum
> phyla_abund$Phylum <- NULL
> # Transpose
> phyla_mat <- t(as.matrix(phyla_abund))
> phyla_mat <- as.data.frame(phyla_mat)
> head(phyla_mat)
      Abditibacteriota Acidobacteriota Actinomycetota Armatimonadota Bacillota
C_R_1     0.0000492000      0.09964075      0.2295920    0.003493579 0.2438614
C_R_2     0.0000000000      0.13349714      0.1711376    0.005266854 0.2356739
C_R_3     0.0000000000      0.11691079      0.1866691    0.004754008 0.2349854
C_R_4     0.0000000000      0.09231763      0.2505835    0.002681711 0.1842877
C_V_1     0.0000899000      0.09906107      0.2083202    0.002291208 0.2697787
C_V_2     0.0001312853      0.11894435      0.1842808    0.003632203 0.2261608
      Bacteria_Unclassified Bacteroidota Balneolota Bdellovibrionota
C_R_1           0.006642720   0.01382658   0.00e+00      0.004723712
C_R_2           0.009269663   0.01362342   0.00e+00      0.003300512
C_R_3           0.009605123   0.01387388   0.00e+00      0.002474025
C_R_4           0.007746934   0.01887088   4.97e-05      0.006058499
C_V_1           0.008266319   0.01437620   0.00e+00      0.003908554
C_V_2           0.009715111   0.01627932   0.00e+00      0.003588503
      Candidatus Eremiobacterota Candidatus Kapabacteria Candidatus Kryptonia
C_R_1               0.0000000000            0.0004428480                    0
C_R_2               0.0000000000            0.0002106742                    0
C_R_3               0.0000000000            0.0001455322                    0
C_R_4               0.0000000000            0.0001489795                    0
C_V_1               0.0001347769            0.0002246282                    0
C_V_2               0.0000000000            0.0000875000                    0
       Chlamydiota Chloroflexota Cyanobacteriota       DTB120 Dadabacteria
C_R_1 0.0008856907    0.07100322     0.001918960 0.0000000000 0.0007872853
C_R_2 0.0013342449    0.08539321     0.002387640 0.0000000000 0.0018258427
C_R_3 0.0022799932    0.07596772     0.001940407 0.0000000000 0.0011642573
C_R_4 0.0014897958    0.07155982     0.003724588 0.0000000000 0.0000000000
C_V_1 0.0010333617    0.07785614     0.002201357 0.0008086617 0.0010782156
C_V_2 0.0007439176    0.08446024     0.001706815 0.0000000000 0.0014003764
      Deferrisomatota Deinococcota Dependentiae Elusimicrobiota Entotheonellaeota
C_R_1               0 0.0000984000 0.0006396640    0.0006396533       0.005461792
C_R_2               0 0.0003511236 0.0004213236    0.0003511236       0.008356742
C_R_3               0 0.0001940429 0.0006306179    0.0002425000       0.005481711
C_R_4               0 0.0000993000 0.0001490000    0.0002482795       0.007101356
C_V_1               0 0.0009883643 0.0004492565    0.0003594539       0.003638977
C_V_2               0 0.0003063706 0.0013128528    0.0006127176       0.005732791
       FCPU426 Fibrobacterota Fusobacteriota       GAL15 Gemmatimonadota
C_R_1 0.00e+00    0.002361856              0 0.000147616      0.03675638
C_R_2 0.00e+00    0.001896067              0 0.000000000      0.03581461
C_R_3 0.00e+00    0.002716579              0 0.000048500      0.03153197
C_R_4 0.00e+00    0.002979590              0 0.000595918      0.03252719
C_V_1 8.99e-05    0.001168067              0 0.000000000      0.03535649
C_V_2 0.00e+00    0.001356615              0 0.000000000      0.03623474
      Halanaerobiaeota Hydrogenedentes Ignavibacteriota Incertae Sedis
C_R_1     0.0004920533    0.0000984000     0.0000000000    0.000049200
C_R_2     0.0003510989    0.0000000000     0.0000000000    0.000070200
C_R_3     0.0004365858    0.0000970000     0.0000000000    0.000000000
C_R_4     0.0005462581    0.0000000000     0.0000000000    0.000000000
C_V_1     0.0017071746    0.0008086617     0.0003594052    0.000044900
C_V_2     0.0005689029    0.0001312853     0.0000875000    0.000175047
      Latescibacterota      MBNT15 Methylomirabilota Myxococcota       NB1-j
C_R_1     0.0022634454 0.000738080       0.008463317  0.03208181 0.004969739
C_R_2     0.0009831461 0.000491573       0.008918539  0.02914311 0.004073034
C_R_3     0.0015523431 0.001552343       0.009217037  0.02163569 0.002474047
C_R_4     0.0023837120 0.000297959       0.007051696  0.02656805 0.002979590
C_V_1     0.0012129925 0.000763736       0.003683903  0.02210339 0.001482546
C_V_2     0.0032383703 0.001225329       0.011421820  0.02743858 0.003588464
      Nitrospirota PAUC34f Patescibacteria Planctomycetota Poribacteria Pseudomonadota
C_R_1  0.007872853       0    0.0013777173      0.04167684            0      0.1610489
C_R_2  0.013132022       0    0.0002808989      0.05182569            0      0.1662216
C_R_3  0.010623848       0    0.0002425322      0.04559996            0      0.1875422
C_R_4  0.011421761       0    0.0003973992      0.04901441            0      0.2002784
C_V_1  0.004896896       0    0.0007187565      0.04524004            0      0.1742218
C_V_2  0.009058685       0    0.0010943411      0.04148627            0      0.1842370
          RCP2-54 Rhodothermota SAR324 clade(Marine group B) Spirochaetota
C_R_1 0.002657088  0.0010825173                 0.0001968213      0.00e+00
C_R_2 0.006320225  0.0002808989                 0.0000702000      0.00e+00
C_R_3 0.005433201  0.0004851072                 0.0001940429      0.00e+00
C_R_4 0.004717684  0.0012414958                 0.0000497000      0.00e+00
C_V_1 0.003773754  0.0007637360                 0.0000449000      4.49e-05
C_V_2 0.004594985  0.0004375941                 0.0000438000      8.75e-05
       Sumerlaeota      TX1A-33 Thermodesulfobacteriota Thermotogota Verrucomicrobiota
C_R_1 0.0003444373 0.0000000000             0.002607877            0       0.008955344
C_R_2 0.0003511236 0.0000000000             0.001685393            0       0.005688128
C_R_3 0.0001940429 0.0000000000             0.001843407            0       0.019258713
C_R_4 0.0000000000 0.0000993000             0.001489795            0       0.008144212
C_V_1 0.0000899000 0.0001797026             0.001437621            0       0.004672190
C_V_2 0.0003063323 0.0000000000             0.002056817            0       0.011859658
               WS2      WS4 Zixibacteria
C_R_1 0.0000492000 0.00e+00     0.00e+00
C_R_2 0.0000000000 0.00e+00     0.00e+00
C_R_3 0.0000000000 0.00e+00     0.00e+00
C_R_4 0.0000993000 0.00e+00     0.00e+00
C_V_1 0.0001797026 0.00e+00     8.99e-05
C_V_2 0.0000000000 8.75e-05     8.75e-05
> # Mean abundance of each phylum
> phyla_mean <- colMeans(phyla_mat)
> # Keep phyla >1% (0.01)
> phyla_keep <- phyla_mean[phyla_mean > 0.01]
> # Subset matrix
> phyla_mat_filt <- phyla_mat[, names(phyla_keep)]
> View(phyla_mat_filt)
> env_scaled <- scale(meta[, c("pH", "EC", "ORP", "Fe", "AP", "NitrateN", "AmmoniaN", "Total N",
+                              "SOC", "Dehydrogenase", "Phosphatase", "Urease")])
> cor_results <- cor(phyla_mat_filt, env_scaled, method = "spearman")
> library(Hmisc)

Attaching package: ‘Hmisc’

The following objects are masked from ‘package:dplyr’:

    src, summarize

The following objects are masked from ‘package:base’:

    format.pval, units

> res <- rcorr(as.matrix(phyla_mat_filt), as.matrix(env_scaled), type = "spearman")
> cor_matrix <- res$r
> p_matrix <- res$P
> cor_env_phy <- cor_matrix[1:ncol(phyla_mat_filt), 
+                           (ncol(phyla_mat_filt)+1):ncol(cor_matrix)]
> p_env_phy <- p_matrix[1:ncol(phyla_mat_filt), 
+                       (ncol(phyla_mat_filt)+1):ncol(cor_matrix)]
> p_adj <- matrix(p.adjust(p_env_phy, method = "BH"),
+                 nrow = nrow(p_env_phy))
> rownames(p_adj) <- rownames(p_env_phy)
> colnames(p_adj) <- colnames(p_env_phy)
> round(cor_env_phy, 3)
                      pH     EC    ORP     Fe     AP NitrateN AmmoniaN Total N    SOC
Acidobacteriota    0.000  0.057 -0.014  0.437  0.153    0.034    0.180   0.009  0.064
Actinomycetota    -0.274  0.157  0.254 -0.368 -0.187    0.139   -0.302   0.189  0.145
Bacillota         -0.211 -0.051  0.059 -0.105 -0.015   -0.001    0.270  -0.008 -0.114
Bacteroidota       0.470 -0.006 -0.503  0.089  0.152    0.014    0.096   0.119 -0.406
Chloroflexota      0.553 -0.087 -0.488  0.181 -0.160   -0.040   -0.097   0.166 -0.548
Gemmatimonadota    0.088 -0.088 -0.208 -0.045 -0.153   -0.015   -0.257   0.069 -0.237
Myxococcota        0.189  0.260 -0.211 -0.002  0.133    0.152   -0.166   0.092 -0.312
Planctomycetota   -0.202  0.077  0.148 -0.004  0.181   -0.159   -0.128  -0.090  0.324
Pseudomonadota     0.330 -0.225 -0.159  0.070  0.141   -0.314   -0.087  -0.309  0.245
Verrucomicrobiota  0.139  0.168 -0.239  0.125  0.496    0.112    0.221   0.049 -0.249
                  Dehydrogenase Phosphatase Urease
Acidobacteriota           0.194       0.180  0.158
Actinomycetota           -0.163      -0.036 -0.275
Bacillota                 0.034       0.342  0.049
Bacteroidota             -0.057      -0.504  0.140
Chloroflexota            -0.240      -0.562 -0.042
Gemmatimonadota           0.039      -0.065 -0.094
Myxococcota               0.209      -0.316  0.100
Planctomycetota           0.219       0.185  0.215
Pseudomonadota           -0.049      -0.128  0.203
Verrucomicrobiota         0.286      -0.125  0.320
> round(p_adj, 3)
                     pH    EC   ORP    Fe    AP NitrateN AmmoniaN Total N   SOC
Acidobacteriota   0.999 0.910 0.996 0.103 0.706    0.927    0.692   0.999 0.899
Actinomycetota    0.550 0.706 0.598 0.295 0.692    0.719    0.440   0.692 0.719
Bacillota         0.671 0.915 0.910 0.819 0.996    0.999    0.556   0.999 0.791
Bacteroidota      0.058 0.999 0.042 0.819 0.706    0.996    0.819   0.774 0.167
Chloroflexota     0.021 0.819 0.043 0.692 0.706    0.927    0.819   0.706 0.021
Gemmatimonadota   0.819 0.819 0.671 0.927 0.706    0.996    0.598   0.889 0.615
Myxococcota       0.692 0.598 0.671 0.999 0.741    0.706    0.706   0.819 0.422
Planctomycetota   0.678 0.866 0.717 0.999 0.692    0.706    0.750   0.819 0.422
Pseudomonadota    0.422 0.671 0.706 0.889 0.719    0.422    0.819   0.422 0.615
Verrucomicrobiota 0.719 0.706 0.615 0.750 0.042    0.791    0.671   0.915 0.615
                  Dehydrogenase Phosphatase Urease
Acidobacteriota           0.692       0.692  0.706
Actinomycetota            0.706       0.927  0.550
Bacillota                 0.927       0.410  0.915
Bacteroidota              0.910       0.042  0.719
Chloroflexota             0.615       0.021  0.927
Gemmatimonadota           0.927       0.899  0.819
Myxococcota               0.671       0.422  0.819
Planctomycetota           0.671       0.692  0.671
Pseudomonadota            0.915       0.750  0.678
Verrucomicrobiota         0.517       0.750  0.422
> sig_levels <- ifelse(p_adj < 0.001, "***",
+                      ifelse(p_adj < 0.01, "**",
+                             ifelse(p_adj < 0.05, "*", "")))
> cor_sig <- paste0(round(cor_env_phy, 2), sig_levels)
> cor_sig
  [1] "0"      "-0.27"  "-0.21"  "0.47"   "0.55*"  "0.09"   "0.19"   "-0.2"   "0.33"  
 [10] "0.14"   "0.06"   "0.16"   "-0.05"  "-0.01"  "-0.09"  "-0.09"  "0.26"   "0.08"  
 [19] "-0.22"  "0.17"   "-0.01"  "0.25"   "0.06"   "-0.5*"  "-0.49*" "-0.21"  "-0.21" 
 [28] "0.15"   "-0.16"  "-0.24"  "0.44"   "-0.37"  "-0.1"   "0.09"   "0.18"   "-0.04" 
 [37] "0"      "0"      "0.07"   "0.13"   "0.15"   "-0.19"  "-0.02"  "0.15"   "-0.16" 
 [46] "-0.15"  "0.13"   "0.18"   "0.14"   "0.5*"   "0.03"   "0.14"   "0"      "0.01"  
 [55] "-0.04"  "-0.01"  "0.15"   "-0.16"  "-0.31"  "0.11"   "0.18"   "-0.3"   "0.27"  
 [64] "0.1"    "-0.1"   "-0.26"  "-0.17"  "-0.13"  "-0.09"  "0.22"   "0.01"   "0.19"  
 [73] "-0.01"  "0.12"   "0.17"   "0.07"   "0.09"   "-0.09"  "-0.31"  "0.05"   "0.06"  
 [82] "0.14"   "-0.11"  "-0.41"  "-0.55*" "-0.24"  "-0.31"  "0.32"   "0.25"   "-0.25" 
 [91] "0.19"   "-0.16"  "0.03"   "-0.06"  "-0.24"  "0.04"   "0.21"   "0.22"   "-0.05" 
[100] "0.29"   "0.18"   "-0.04"  "0.34"   "-0.5*"  "-0.56*" "-0.06"  "-0.32"  "0.18"  
[109] "-0.13"  "-0.12"  "0.16"   "-0.28"  "0.05"   "0.14"   "-0.04"  "-0.09"  "0.1"   
[118] "0.22"   "0.2"    "0.32"  
> library(reshape2)
> cor_df <- melt(cor_env_phy)
> p_df   <- melt(p_adj)
> colnames(cor_df) <- c("Phylum", "Variable", "R")
> colnames(p_df)   <- c("Phylum", "Variable", "P_adj")
> final_df <- merge(cor_df, p_df, by = c("Phylum", "Variable"))
> # Add significance
> final_df$Significance <- ifelse(final_df$P_adj < 0.001, "***",
+                                 ifelse(final_df$P_adj < 0.01, "**",
+                                        ifelse(final_df$P_adj < 0.05, "*", "")))
> head(final_df)
           Phylum      Variable          R     P_adj Significance
1 Acidobacteriota      AmmoniaN 0.18049566 0.6923427             
2 Acidobacteriota            AP 0.15298014 0.7061235             
3 Acidobacteriota Dehydrogenase 0.19406352 0.6923427             
4 Acidobacteriota            EC 0.05662806 0.9096501             
5 Acidobacteriota            Fe 0.43686446 0.1029504             
6 Acidobacteriota      NitrateN 0.03443200 0.9271970             
> write.csv(final_df, "phyla_env_spearman_results.csv", row.names = FALSE)
> library(pheatmap)
> pheatmap(cor_env_phy,
+          display_numbers = sig_levels,
+          number_color = "black",
+          fontsize_number = 10,
+          cluster_rows = TRUE,
+          cluster_cols = TRUE)
