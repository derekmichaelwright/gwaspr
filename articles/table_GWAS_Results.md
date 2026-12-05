# Summary Tables

``` r

library(gwaspr)
```

## table_GWAS_Results()

The function
[`table_GWAS_Results()`](https://derekmichaelwright.github.io/gwaspr/reference/table_GWAS_Results.md)
creates a table of GWAS results.

Specifying a `folder` is all that is required to produce a GWAS results
table.

``` r

myResults <- table_GWAS_Results(
  # Specify a folder with GWAS results
  folder = "GWAS_Results/" )
```

Customization

``` r

myResults <- table_GWAS_Results(
  # Specify a folder with GWAS results
  folder = "GWAS_Results/",
  # Set threshold level
  threshold = 6.7, 
  # Set suggestive threshold level
  sug.threshold = 5 )
# Save
write.csv(myResults, "GWAS_Results_Table.csv", row.names = F)
```

``` r

read.csv("GWAS_Results_Table.csv")[1:20,]
```

    ##                        SNP Chr       Pos negLog10_P          Trait   Model
    ## 1  Lcu.1GRN.Chr1p365986872   1 365986872  174.75587        Cot_RvY   BLINK
    ## 2  Lcu.1GRN.Chr1p365986872   1 365986872  153.93403        Cot_RvY    MLMM
    ## 3  Lcu.1GRN.Chr1p365986872   1 365986872  127.48387        Cot_RvY FarmCPU
    ## 4  Lcu.1GRN.Chr1p361840399   1 361840399   83.66175        Cot_RvY   BLINK
    ## 5  Lcu.1GRN.Chr1p361840399   1 361840399   46.15717        Cot_RvY FarmCPU
    ## 6  Lcu.1GRN.Chr1p361856257   1 361856257   39.47138        Cot_RvY    MLMM
    ## 7  Lcu.1GRN.Chr1p365986872   1 365986872   36.54581        Cot_RvY     GLM
    ## 8  Lcu.1GRN.Chr1p365318023   1 365318023   34.75209        Cot_RvY     GLM
    ## 9  Lcu.1GRN.Chr1p365318027   1 365318027   34.55222        Cot_RvY     GLM
    ## 10   Lcu.1GRN.Chr5p1658484   5   1658484   33.97848 DTF_Nepal_2017   BLINK
    ## 11 Lcu.1GRN.Chr1p368962767   1 368962767   33.59588        Cot_RvY     GLM
    ## 12  Lcu.1GRN.Chr2p44546658   2  44546658   33.04272 DTF_Nepal_2017 FarmCPU
    ## 13 Lcu.1GRN.Chr1p365786633   1 365786633   30.17116        Cot_RvY     GLM
    ## 14 Lcu.1GRN.Chr1p365987296   1 365987296   29.66285        Cot_RvY     GLM
    ## 15 Lcu.1GRN.Chr1p365785855   1 365785855   29.66141        Cot_RvY     GLM
    ## 16 Lcu.1GRN.Chr1p361407757   1 361407757   29.48684        Cot_RvY FarmCPU
    ## 17 Lcu.1GRN.Chr1p367671439   1 367671439   29.48364        Cot_RvY     GLM
    ## 18 Lcu.1GRN.Chr1p365986872   1 365986872   29.18507        Cot_RvY     MLM
    ## 19 Lcu.1GRN.Chr1p367608559   1 367608559   29.09594        Cot_RvY     GLM
    ## 20 Lcu.1GRN.Chr1p365313844   1 365313844   28.98563        Cot_RvY     GLM
    ##      Threshold       P.value        MAF effect   H.B.P.Value      pval Type
    ## 1  Significant 1.754402e-175 0.47096774     NA 5.901229e-170 174.75587  NYC
    ## 2  Significant 1.164052e-154 0.47096774     NA 3.915488e-149 153.93403  NYC
    ## 3  Significant 3.281941e-128 0.47096774     NA 1.103937e-122 127.48387  NYC
    ## 4  Significant  2.178943e-84 0.04193548     NA  3.664623e-79  83.66175  NYC
    ## 5  Significant  6.963600e-47 0.04193548     NA  1.171163e-41  46.15717  NYC
    ## 6  Significant  3.377658e-40 0.04516129     NA  5.680663e-35  39.47138  NYC
    ## 7  Significant  2.845683e-37 0.47096774     NA  9.571939e-32  36.54581  NYC
    ## 8  Significant  1.769760e-35 0.47096774     NA  2.976445e-30  34.75209  NYC
    ## 9  Significant  2.803987e-35 0.47258065     NA  3.143895e-30  34.55222  NYC
    ## 10 Significant  1.050791e-34 0.12345679     NA  3.534516e-29  33.97848  NYC
    ## 11 Significant  2.535833e-34 0.43225806     NA  2.132426e-29  33.59588  NYC
    ## 12 Significant  9.063107e-34 0.06790123     NA  3.048530e-28  33.04272  NYC
    ## 13 Significant  6.742839e-31 0.43225806     NA  4.536137e-26  30.17116  NYC
    ## 14 Significant  2.173474e-30 0.42741935     NA  1.047873e-25  29.66285  NYC
    ## 15 Significant  2.180688e-30 0.43064516     NA  1.047873e-25  29.66141  NYC
    ## 16 Significant  3.259584e-30 0.15000000     NA  3.654722e-25  29.48684  NYC
    ## 17 Significant  3.283698e-30 0.42741935     NA  1.380660e-25  29.48364  NYC
    ## 18 Significant  6.530328e-30 0.47096774     NA  2.196587e-24  29.18507  NYC
    ## 19 Significant  8.017910e-30 0.45000000     NA  2.996623e-25  29.09594  NYC
    ## 20 Significant  1.033634e-29 0.41774194     NA  3.114483e-25  28.98563  NYC
    ##    negLog10_HBP      Effect
    ## 1     169.22906 -0.46837845
    ## 2     148.40721 -0.49056078
    ## 3     121.95706 -0.49543836
    ## 4      78.43597 -0.46035890
    ## 5      40.93138 -0.47155436
    ## 6      34.24560 -1.49473301
    ## 7      31.01900 -0.45583432
    ## 8      29.52630 -0.44709570
    ## 9      29.50253 -0.44512589
    ## 10     28.45167 12.56191501
    ## 11     28.67113 -0.43780205
    ## 12     27.51591 -1.31597037
    ## 13     25.34331 -0.41587018
    ## 14     24.97969 -0.41397885
    ## 15     24.97969 -0.41358916
    ## 16     24.43715 -0.02021127
    ## 17     24.85991 -0.40080355
    ## 18     23.65825 -0.43389870
    ## 19     24.52337 -0.40334263
    ## 20     24.50661 -0.41997102

------------------------------------------------------------------------

## table_GWAS_Results_Summary()

The function
[`table_GWAS_Results_Summary()`](https://derekmichaelwright.github.io/gwaspr/reference/table_GWAS_Results_Summary.md)
creates a summary table of GWAS results.

Specifying a `folder` is all that is required to produce a GWAS summary
results table.

``` r

mySummary <- table_GWAS_Results_Summary(
  # Load table_GWAS_Results() object 
  xx = myResults )
```

Customization

``` r

mySummary <- table_GWAS_Results_Summary(
  # Load table_GWAS_Results() object 
  xx = myResults, 
  # Should markers be binned
  binMarkers = T, 
  # Set the size of the bin
  binSize = 5000000 )
# Save
write.csv(mySummary, "GWAS_Results_Summary_Table.csv", row.names = F)
```

``` r

read.csv("GWAS_Results_Summary_Table.csv")[1:20,]
```

    ##                        SNP Chr       Pos Hits max_negLog10_P
    ## 1  Lcu.1GRN.Chr1p365986872   1 365986872  774      174.75587
    ## 2  Lcu.1GRN.Chr1p361840399   1 361840399  252       83.66175
    ## 3    Lcu.1GRN.Chr5p1658484   5   1658484  308       33.97848
    ## 4  Lcu.1GRN.Chr1p368962767   1 368962767  142       33.59588
    ## 5   Lcu.1GRN.Chr2p44546658   2  44546658  334       33.04272
    ## 6  Lcu.1GRN.Chr1p357509147   1 357509147  128       27.09940
    ## 7  Lcu.1GRN.Chr1p351845237   1 351845237  225       27.01084
    ## 8  Lcu.1GRN.Chr1p371692181   1 371692181  161       24.49782
    ## 9  Lcu.1GRN.Chr1p381165558   1 381165558  153       23.48246
    ## 10  Lcu.1GRN.Chr1p27007485   1  27007485   63       23.11123
    ## 11 Lcu.1GRN.Chr1p354861007   1 354861007   10       20.28975
    ## 12  Lcu.1GRN.Chr1p99875893   1  99875893    7       20.17852
    ## 13 Lcu.1GRN.Chr1p254231226   1 254231226    9       20.16342
    ## 14  Lcu.1GRN.Chr1p69356154   1  69356154    4       20.10776
    ## 15 Lcu.1GRN.Chr1p283453538   1 283453538    5       20.10147
    ## 16 Lcu.1GRN.Chr1p103758902   1 103758902   11       19.77900
    ## 17 Lcu.1GRN.Chr1p498741745   1 498741745   71       19.75702
    ## 18 Lcu.1GRN.Chr1p331833477   1 331833477    3       19.69565
    ## 19 Lcu.1GRN.Chr1p231345523   1 231345523    5       19.55406
    ## 20 Lcu.1GRN.Chr1p297644510   1 297644510   10       19.55406
    ##                                                     Traits
    ## 1                                                  Cot_RvY
    ## 2                                                  Cot_RvY
    ## 3  DTF_Nepal_2017;DTF_Sask_2017_CV_b;Cot_RvY;DTF_Sask_2017
    ## 4                                                  Cot_RvY
    ## 5                             DTF_Nepal_2017;DTF_Sask_2017
    ## 6                                                  Cot_RvY
    ## 7                                   Cot_RvY;DTF_Nepal_2017
    ## 8                                   Cot_RvY;DTF_Nepal_2017
    ## 9                                   Cot_RvY;DTF_Nepal_2017
    ## 10               Cot_RvY;DTF_Sask_2017_CV_b;DTF_Nepal_2017
    ## 11                                                 Cot_RvY
    ## 12                                                 Cot_RvY
    ## 13                                                 Cot_RvY
    ## 14                                                 Cot_RvY
    ## 15                                                 Cot_RvY
    ## 16                                                 Cot_RvY
    ## 17 Cot_RvY;DTF_Sask_2017_CV_b;DTF_Nepal_2017;DTF_Sask_2017
    ## 18                                                 Cot_RvY
    ## 19                                                 Cot_RvY
    ## 20                                  Cot_RvY;DTF_Nepal_2017
    ##                        Models
    ## 1  BLINK;MLMM;FarmCPU;GLM;MLM
    ## 2  BLINK;FarmCPU;MLMM;GLM;MLM
    ## 3  BLINK;FarmCPU;MLMM;GLM;MLM
    ## 4                     GLM;MLM
    ## 5  FarmCPU;GLM;BLINK;MLMM;MLM
    ## 6                     GLM;MLM
    ## 7                     GLM;MLM
    ## 8       GLM;MLM;FarmCPU;BLINK
    ## 9                     GLM;MLM
    ## 10     MLMM;GLM;FarmCPU;BLINK
    ## 11                    GLM;MLM
    ## 12               GLM;MLMM;MLM
    ## 13                    GLM;MLM
    ## 14                  GLM;BLINK
    ## 15                    GLM;MLM
    ## 16                    GLM;MLM
    ## 17                    GLM;MLM
    ## 18                    GLM;MLM
    ## 19                    GLM;MLM
    ## 20                    GLM;MLM
