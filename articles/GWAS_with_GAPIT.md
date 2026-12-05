# Run GWAS with GAPIT

## Instal `GAPIT`

``` r

devtools::install_github("jiabowang/GAPIT")
```

## Load `GAPIT`

``` r

library(GAPIT)
```

Before the `gwaspr` package can be used, we first need to run GWAS with
`GAPIT`.

## Data

- [Genotype data
  (gwaspr_myG_hmp.zip)](https://derekmichaelwright.github.io/gwaspr/articles/gwaspr_myG_hmp.zip)
- [Phenotype data
  (gwaspr_myY.csv)](https://derekmichaelwright.github.io/gwaspr/articles/gwaspr_myY.csv)
- [Covariate data
  (gwaspr_myCV.csv)](https://derekmichaelwright.github.io/gwaspr/articles/gwaspr_myCV.csv)

## Genotype data (myG)

Our population, the LDP, was genotyped using an *exome caputure array*
and filtered with the following criteria to yield a data set of 336,367
SNPs, stored in our object `myG`.

- Only Bi-allelic = TRUE
- Minimum Read Depth = 3
- Minor Allele Frequency = \>5%
- Maximum Missing Frequency = 25%
- Heterozygous = \<25%

> Note: `header = T`

``` r

# Load our genotype file in hapmap format (note: header = F)
myG <- read.csv("Data/gwaspr_myG_hmp.csv", header = F)
```

``` r

# Map + marker Info
myG[1:10,1:11]
```

    ##                      V1      V2    V3     V4     V5       V6     V7       V8
    ## 1                    V1      V2    V3     V4     V5       V6     V7       V8
    ## 2                    rs alleles chrom    pos strand assembly center protLSID
    ## 3  Lcu.1GRN.Chr1p853882     A/G     1 853882   <NA>     <NA>   <NA>     <NA>
    ## 4  Lcu.1GRN.Chr1p854117     G/A     1 854117   <NA>     <NA>   <NA>     <NA>
    ## 5  Lcu.1GRN.Chr1p854159     A/C     1 854159   <NA>     <NA>   <NA>     <NA>
    ## 6  Lcu.1GRN.Chr1p854174     C/G     1 854174   <NA>     <NA>   <NA>     <NA>
    ## 7  Lcu.1GRN.Chr1p870836     A/G     1 870836   <NA>     <NA>   <NA>     <NA>
    ## 8  Lcu.1GRN.Chr1p870898     C/T     1 870898   <NA>     <NA>   <NA>     <NA>
    ## 9  Lcu.1GRN.Chr1p870903     G/A     1 870903   <NA>     <NA>   <NA>     <NA>
    ## 10 Lcu.1GRN.Chr1p871108     A/G     1 871108   <NA>     <NA>   <NA>     <NA>
    ##           V9   V10    V11
    ## 1         V9   V10    V11
    ## 2  assayLSID panel QCcode
    ## 3       <NA>  <NA>   <NA>
    ## 4       <NA>  <NA>   <NA>
    ## 5       <NA>  <NA>   <NA>
    ## 6       <NA>  <NA>   <NA>
    ## 7       <NA>  <NA>   <NA>
    ## 8       <NA>  <NA>   <NA>
    ## 9       <NA>  <NA>   <NA>
    ## 10      <NA>  <NA>   <NA>

``` r

# genotrype calls
myG[1:10,12:17]
```

    ##             V12             V13          V14            V15            V16
    ## 1           V12             V13          V14            V15            V16
    ## 2  X3156.11_AGL CDC_Asterix_AGL CDC_QG.1_AGL CDC_Cherie_AGL CDC_Glamis_AGL
    ## 3             G               A            G              G              A
    ## 4             G               G            N              G              A
    ## 5             C               C            N              C              C
    ## 6             G               G            N              G              G
    ## 7             G               G            N              N              G
    ## 8             T               C            T              N              C
    ## 9             G               G            G              N              A
    ## 10            A               A            A              A              A
    ##             V17
    ## 1           V17
    ## 2  CDC_Gold_AGL
    ## 3             G
    ## 4             G
    ## 5             C
    ## 6             G
    ## 7             G
    ## 8             T
    ## 9             G
    ## 10            A

## Phenotype data (myY)

``` r

# Load our phenotype file
myY <- read.csv("Data/gwaspr_myY.csv")
```

``` r

myY[1:15,c("myG_Name","Cot_RvY","DTF_Nepal_2017","DTF_Sask_2017")]
```

    ##             myG_Name Cot_RvY DTF_Nepal_2017 DTF_Sask_2017
    ## 1    CDC_Asterix_AGL       0          128.0          54.7
    ## 2      CDC_Rosie_AGL       1          123.3          59.0
    ## 3       X3156.11_AGL       1          125.3          60.7
    ## 4  CDC_Greenstar_AGL       0          121.0          56.7
    ## 5     CDC_Cherie_AGL       1          125.3          54.3
    ## 6     CDC_Glamis_AGL       0          123.0          59.0
    ## 7       CDC_Gold_AGL       0          125.3          54.0
    ## 8       CDC_Imax_AGL       1          128.7          53.0
    ## 9    CDC_Impower_AGL       0          123.3          57.0
    ## 10      CDC_KR.1_AGL       1          121.7          57.0
    ## 11     CDC_LeMay_AGL       0          126.7          55.7
    ## 12     CDC_Maxim_AGL       1          125.7          54.3
    ## 13      CDC_QG.1_AGL      NA          126.7          57.7
    ## 14 CDC_Red_Rider_AGL       1          123.5          57.0
    ## 15   CDC_Redcoat_AGL       1          126.7          57.7

------------------------------------------------------------------------

## Run GWAS

Run GWAS on the 3 traits `myY`

``` r

# Run GWAS
myGAPIT <- GAPIT( 
  # Phenotype data
  Y = myY[,c("myG_Name","Cot_RvY","DTF_Nepal_2017","DTF_Sask_2017")],
  # Genotype data
  G = myG, 
  # Set PCA number
  PCA.total = 4,
  # Select Models
  model = c("GLM","MLM","MLMM","FarmCPU","BLINK") )
```

------------------------------------------------------------------------

## GWAS with covariate

Run GWAS on the `DTF_Sask_2017` trait with `b` as a covariate.

``` r

# Prep data
myY2 <- myY[,c("Name","DTF_Sask_2017")]
# Rename the trait to be rerun with a covariate
colnames(myY2)[2] <- "DTF_Sask_2017_CV_b"
# Run GWAS with a covariate
myGAPIT <- GAPIT(
  # Phenotype data
  Y = myY2[,c("myG_Name","DTF_Sask_2017_CV_b")],
  # Genotype data
  G = myG,
  # Covariate data
  CV = myY[,c("myG_Name","b_coef")],
  # Set PCA number
  PCA.total = 0,
  # Select Models
  model = c("GLM","MLM","MLMM","FarmCPU","BLINK") )
```
