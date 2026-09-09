## Two way anova on alpha diversity indices

alpha <- read.csv("Supplementary tables/Table S12/Raw file/alpha.csv",
                  row.names = 1, check.names = FALSE)
head(alpha)
colnames(alpha) <- c("Soil", "Treatment", "Replicate",
                     "Observed", "Shannon", "Evenness")
alpha$Soil <- factor(alpha$Soil)
alpha$Treatment <- factor(alpha$Treatment)

aov_obs <- aov(Observed ~ Soil * Treatment, data = alpha)
summary(aov_obs)

aov_shan <- aov(Shannon ~ Soil * Treatment, data = alpha)
summary(aov_shan)

aov_even <- aov(Evenness ~ Soil * Treatment, data = alpha)
summary(aov_even)

shapiro.test(residuals(aov_obs))
shapiro.test(residuals(aov_shan))

library(car)
leveneTest(Observed ~ Soil * Treatment, data = alpha)
leveneTest(Shannon ~ Soil * Treatment, data = alpha)

kruskal.test(Observed ~ interaction(Soil, Treatment), data = alpha)
kruskal.test(Shannon ~ interaction(Soil, Treatment), data = alpha)

TukeyHSD(aov_obs)
TukeyHSD(aov_shan)




##Output
 alpha <- read.csv("Supplementary tables/Table S12/Raw file/alpha.csv",
+                   row.names = 1, check.names = FALSE)
> head(alpha)
     Soil type Treatment Replicate Observed ASVs Shannon Index Evenness Index
T1R1         C         R         1           577      5.202483      0.8182781
T1R2         C         R         2           479      5.053762      0.8188605
T1R3         C         R         3           553      5.136814      0.8133845
T1R4         C         R         4           512      5.243198      0.8404818
T2R1         C         V         1           607      5.366079      0.8373340
T2R2         C         V         2           657      5.282848      0.8142887
> colnames(alpha) <- c("Soil", "Treatment", "Replicate",
+                      "Observed", "Shannon", "Evenness")
> alpha$Soil <- factor(alpha$Soil)
> alpha$Treatment <- factor(alpha$Treatment)
> aov_obs <- aov(Observed ~ Soil * Treatment, data = alpha)
> summary(aov_obs)
               Df Sum Sq Mean Sq F value Pr(>F)  
Soil            2  18754    9377   2.552 0.0966 .
Treatment       2  35052   17526   4.770 0.0168 *
Soil:Treatment  4   3734     933   0.254 0.9047  
Residuals      27  99213    3675                 
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
> aov_shan <- aov(Shannon ~ Soil * Treatment, data = alpha)
> summary(aov_shan)
               Df Sum Sq Mean Sq F value Pr(>F)  
Soil            2 0.0237 0.01187   0.965 0.3937  
Treatment       2 0.0919 0.04596   3.737 0.0369 *
Soil:Treatment  4 0.0245 0.00613   0.499 0.7369  
Residuals      27 0.3320 0.01230                 
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
> aov_even <- aov(Evenness ~ Soil * Treatment, data = alpha)
> summary(aov_even)
               Df   Sum Sq   Mean Sq F value Pr(>F)  
Soil            2 0.000290 0.0001449   0.678 0.5161  
Treatment       2 0.001186 0.0005929   2.773 0.0803 .
Soil:Treatment  4 0.000566 0.0001414   0.661 0.6242  
Residuals      27 0.005773 0.0002138                 
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
> shapiro.test(residuals(aov_obs))

	Shapiro-Wilk normality test

data:  residuals(aov_obs)
W = 0.94803, p-value = 0.09068

> shapiro.test(residuals(aov_shan))

	Shapiro-Wilk normality test

data:  residuals(aov_shan)
W = 0.97858, p-value = 0.6974

> library(car)
Loading required package: carData

Attaching package: ‘car’

The following object is masked from ‘package:dplyr’:

    recode

> leveneTest(Observed ~ Soil * Treatment, data = alpha)
Levene's Test for Homogeneity of Variance (center = median)
      Df F value Pr(>F)
group  8  0.4216 0.8978
      27               
> leveneTest(Shannon ~ Soil * Treatment, data = alpha)
Levene's Test for Homogeneity of Variance (center = median)
      Df F value Pr(>F)
group  8  1.5551 0.1852
      27               
> 
> 
> kruskal.test(Observed ~ interaction(Soil, Treatment), data = alpha)

	Kruskal-Wallis rank sum test

data:  Observed by interaction(Soil, Treatment)
Kruskal-Wallis chi-squared = 14.045, df = 8, p-value = 0.08059

> kruskal.test(Shannon ~ interaction(Soil, Treatment), data = alpha)

	Kruskal-Wallis rank sum test

data:  Shannon by interaction(Soil, Treatment)
Kruskal-Wallis chi-squared = 10.072, df = 8, p-value = 0.26

> TukeyHSD(aov_obs)
  Tukey multiple comparisons of means
    95% family-wise confidence level

Fit: aov(formula = Observed ~ Soil * Treatment, data = alpha)

$Soil
         diff        lwr       upr     p adj
N-C  55.83333  -5.525336 117.19200 0.0797559
O-C  25.41667 -35.942003  86.77534 0.5665886
O-N -30.41667 -91.775336  30.94200 0.4467690

$Treatment
         diff        lwr       upr     p adj
R-J -39.58333 -100.94200  21.77534 0.2631293
V-J  36.83333  -24.52534  98.19200 0.3121700
V-R  76.41667   15.05800 137.77534 0.0124445

$`Soil:Treatment`
          diff         lwr       upr     p adj
N:J-C:J  50.50  -93.722442 194.72244 0.9544755
O:J-C:J  33.00 -111.222442 177.22244 0.9968549
C:R-C:J -39.25 -183.472442 104.97244 0.9900354
N:R-C:J   6.25 -137.972442 150.47244 1.0000000
O:R-C:J  -2.25 -146.472442 141.97244 1.0000000
C:V-C:J  38.75 -105.472442 182.97244 0.9908257
N:V-C:J 110.25  -33.972442 254.47244 0.2440271
O:V-C:J  45.00  -99.222442 189.22244 0.9766686
O:J-N:J -17.50 -161.722442 126.72244 0.9999699
C:R-N:J -89.75 -233.972442  54.47244 0.4974673
N:R-N:J -44.25 -188.472442  99.97244 0.9789184
O:R-N:J -52.75 -196.972442  91.47244 0.9421667
C:V-N:J -11.75 -155.972442 132.47244 0.9999986
N:V-N:J  59.75  -84.472442 203.97244 0.8904702
O:V-N:J  -5.50 -149.722442 138.72244 1.0000000
C:R-O:J -72.25 -216.472442  71.97244 0.7496502
N:R-O:J -26.75 -170.972442 117.47244 0.9992839
O:R-O:J -35.25 -179.472442 108.97244 0.9950819
C:V-O:J   5.75 -138.472442 149.97244 1.0000000
N:V-O:J  77.25  -66.972442 221.47244 0.6803832
O:V-O:J  12.00 -132.222442 156.22244 0.9999984
N:R-C:R  45.50  -98.722442 189.72244 0.9750734
O:R-C:R  37.00 -107.222442 181.22244 0.9932139
C:V-C:R  78.00  -66.222442 222.22244 0.6696135
N:V-C:R 149.50    5.277558 293.72244 0.0378551
O:V-C:R  84.25  -59.972442 228.47244 0.5779805
O:R-N:R  -8.50 -152.722442 135.72244 0.9999999
C:V-N:R  32.50 -111.722442 176.72244 0.9971679
N:V-N:R 104.00  -40.222442 248.22244 0.3104639
O:V-N:R  38.75 -105.472442 182.97244 0.9908257
C:V-O:R  41.00 -103.222442 185.22244 0.9868464
N:V-O:R 112.50  -31.722442 256.72244 0.2227465
O:V-O:R  47.25  -96.972442 191.47244 0.9688566
N:V-C:V  71.50  -72.722442 215.72244 0.7595584
O:V-C:V   6.25 -137.972442 150.47244 1.0000000
O:V-N:V -65.25 -209.472442  78.97244 0.8354983

> TukeyHSD(aov_shan)
  Tukey multiple comparisons of means
    95% family-wise confidence level

Fit: aov(formula = Shannon ~ Soil * Treatment, data = alpha)

$Soil
            diff         lwr        upr     p adj
N-C  0.050021031 -0.06222674 0.16226880 0.5193567
O-C -0.008007803 -0.12025557 0.10423997 0.9829102
O-N -0.058028834 -0.17027660 0.05421894 0.4173525

$Treatment
          diff          lwr       upr     p adj
R-J 0.02379687 -0.088450902 0.1360446 0.8595150
V-J 0.11708447  0.004836703 0.2293322 0.0396254
V-R 0.09328761 -0.018960165 0.2055354 0.1172717

$`Soil:Treatment`
                diff         lwr       upr     p adj
N:J-C:J -0.010614826 -0.27445118 0.2532215 1.0000000
O:J-C:J -0.004742220 -0.26857857 0.2590941 1.0000000
C:R-C:J -0.030513354 -0.29434971 0.2333230 0.9999792
N:R-C:J  0.079953723 -0.18388263 0.3437901 0.9804473
O:R-C:J  0.006593188 -0.25724316 0.2704295 1.0000000
C:V-C:J  0.114024421 -0.14981193 0.3778608 0.8662049
N:V-C:J  0.164235263 -0.09960109 0.4280716 0.4970796
O:V-C:J  0.057636689 -0.20619966 0.3214730 0.9977151
O:J-N:J  0.005872606 -0.25796375 0.2697090 1.0000000
C:R-N:J -0.019898528 -0.28373488 0.2439378 0.9999993
N:R-N:J  0.090568550 -0.17326780 0.3544049 0.9592765
O:R-N:J  0.017208014 -0.24662834 0.2810444 0.9999998
C:V-N:J  0.124639247 -0.13919711 0.3884756 0.8020674
N:V-N:J  0.174850089 -0.08898626 0.4386864 0.4159342
O:V-N:J  0.068251516 -0.19558484 0.3320879 0.9928328
C:R-O:J -0.025771134 -0.28960749 0.2380652 0.9999944
N:R-O:J  0.084695944 -0.17914041 0.3485323 0.9723638
O:R-O:J  0.011335408 -0.25250094 0.2751718 1.0000000
C:V-O:J  0.118766641 -0.14506971 0.3826030 0.8391107
N:V-O:J  0.168977483 -0.09485887 0.4328138 0.4601644
O:V-O:J  0.062378910 -0.20145744 0.3262153 0.9960684
N:R-C:R  0.110467078 -0.15336928 0.3743034 0.8847519
O:R-C:R  0.037106542 -0.22672981 0.3009429 0.9999075
C:V-C:R  0.144537775 -0.11929858 0.4083741 0.6550054
N:V-C:R  0.194748617 -0.06908774 0.4585850 0.2830756
O:V-C:R  0.088150044 -0.17568631 0.3519864 0.9651066
O:R-N:R -0.073360535 -0.33719689 0.1904758 0.9885689
C:V-N:R  0.034070698 -0.22976566 0.2979071 0.9999516
N:V-N:R  0.084281539 -0.17955481 0.3481179 0.9731540
O:V-N:R -0.022317034 -0.28615339 0.2415193 0.9999982
C:V-O:R  0.107431233 -0.15640512 0.3712676 0.8993309
N:V-O:R  0.157642075 -0.10619428 0.4214784 0.5496264
O:V-O:R  0.051043502 -0.21279285 0.3148799 0.9990303
N:V-C:V  0.050210842 -0.21362551 0.3140472 0.9991381
O:V-C:V -0.056387731 -0.32022408 0.2074486 0.9980384
O:V-N:V -0.106598573 -0.37043493 0.1572378 0.9031258
