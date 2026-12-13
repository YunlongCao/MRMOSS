MR-MOSS tutorial
================

- [Installation](#installation)
- [Quick start](#quick-start)
- [Input](#input)
- [Preparing the summary statistics](#preparing-the-summary-statistics)
- [Estimating the outcome correlation
  matrix](#estimating-the-outcome-correlation-matrix)
- [Fitting the model](#fitting-the-model)
- [Results](#results)
- [Reproducing the global tests of the positive control
  analysis](#reproducing-the-global-tests-of-the-positive-control-analysis)
- [Error messages](#error-messages)
- [Questions](#questions)

This tutorial shows how to run MR-MOSS with the R package MRMOSS: how to
prepare the input from GWAS summary statistics, how to fit the model and
how to read the results. The example is the positive control analysis of
systolic blood pressure (SBP) in the MR-MOSS paper (“Scalable joint
Mendelian randomization of correlated outcomes using summary
statistics”), with a GWAS of SBP from the UK Biobank and GWAS of nine
diseases from FinnGen. All data are included in the package, and the
code can be run in the order given.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("YunlongCao/MRMOSS")
```

R 4.1 or later is required. The package contains C++ code that is
compiled during installation, which requires Rtools on Windows, and the
Xcode command line tools and GNU Fortran on macOS (see
<https://mac.r-project.org/tools/>).

## Quick start

``` r
library(MRMOSS)

path <- system.file("extdata", "positive_control", package = "MRMOSS")
data <- read_mrmoss_summary_stats(file.path(path, "SBP_5e-08.tsv.gz"))
R <- read_outcome_correlation(file.path(path, "outcome_correlation.tsv"))

fit <- fit_mrmoss(data, R)
fit
```

    #> MR-MOSS fit with 9 outcomes and 427 instruments
    #> 
    #> Causal effect estimates and outcome-specific tests:
    #>  outcome    beta     lrt  p_value
    #>      CAD 0.15360 167.838 2.19e-38
    #>       IS 0.06993  90.865 1.54e-21
    #>      PAD 0.10710 136.381 1.65e-31
    #>      AAA 0.00327   0.158 6.91e-01
    #>       HF 0.09775 125.319 4.33e-29
    #>       AF 0.21100 249.310 3.67e-56
    #>       AS 0.05537  37.335 9.95e-10
    #>      CKD 0.06400  54.057 1.95e-13
    #>      T2D 0.11923  59.650 1.13e-14
    #> 
    #> Global test: LRT = 476.4 on 9 df, P = 6.51e-97

`SBP_5e-08.tsv.gz` holds the 427 instruments for SBP selected at P \< 5
× 10<sup>-8</sup>, and `outcome_correlation.tsv` holds the correlation
matrix of the nine outcomes. The outcomes are major coronary heart
disease events (`CAD`), ischemic stroke (`IS`), peripheral artery
disease (`PAD`), abdominal aortic aneurysm (`AAA`), heart failure
(`HF`), atrial fibrillation and flutter (`AF`), calcific aortic valve
stenosis (`AS`), chronic kidney disease (`CKD`) and type 2 diabetes
(`T2D`). `fit_mrmoss()` estimates the causal effects of SBP on the nine
outcomes in a joint model, which takes about one second for this
example. The following sections describe the input and the results in
turn. Every function has a help page with an example, such as
`?fit_mrmoss`.

## Input

MR-MOSS needs the summary statistics of the instruments and the
correlation matrix of the outcomes.

### Summary statistics

`fit_mrmoss()` takes the summary statistics as a list with four
elements:

``` r
str(data[c("gamma_hat", "Gamma_hat", "n1", "n2")], give.attr = FALSE)
```

    #> List of 4
    #>  $ gamma_hat: num [1:427] 0.00972 -0.01208 0.01365 -0.01035 -0.00865 ...
    #>  $ Gamma_hat: num [1:427, 1:9] 0.000839 0.000229 0.005612 -0.003005 -0.001661 ...
    #>  $ n1       : int 417001
    #>  $ n2       : num 448379

- `gamma_hat`: the standardized SNP-exposure associations of the p
  instruments.
- `Gamma_hat`: the p × m matrix of standardized SNP-outcome
  associations, with the outcome names as column names.
- `n1` and `n2`: the sample sizes of the exposure GWAS and of the
  outcome GWAS.

The list can be created in R, as shown in [Preparing the summary
statistics](#preparing-the-summary-statistics), or read with
`read_mrmoss_summary_stats()` from a tab-delimited file, which may be
gzip-compressed, with one row per instrument and the following columns:

| Column | Content |
|----|----|
| `SNP` | Variant identifier |
| `effect_allele`, `other_allele` | Alleles of the variant. All associations refer to `effect_allele` |
| `exposure_sample_size` | Sample size of the exposure GWAS, the same value in every row |
| `outcome_sample_size` | Sample size of the outcome GWAS, the same value in every row |
| `beta_exposure` | Standardized SNP-exposure association |
| `beta_outcome_<name>` | Standardized SNP-outcome association, one column for each outcome |

The columns `beta_exposure` and `beta_outcome_<name>` hold standardized
associations, not the effect size estimates reported by the GWAS.
`read_mrmoss_summary_stats()` does not align or standardize the
associations.

The input must meet the following requirements.

- The instruments are independent variants that are associated with the
  exposure.
- The associations with the exposure and with all outcomes refer to the
  same effect allele.
- The associations are standardized as the z-score divided by the square
  root of the GWAS sample size. This is the scale of the MR-MOSS model,
  in which the exposure, the outcomes and the genotypes have variance
  one.
- There is one sample size for the exposure GWAS and one for the outcome
  GWAS. In the positive control analysis, the outcome sample size is the
  mean of the sample sizes of the nine outcome GWAS.
- There are no missing values. An instrument must be available in the
  exposure GWAS and in the GWAS of every outcome.
- The exposure GWAS and the outcome GWAS come from independent samples.
  The outcome GWAS may share participants, which is accounted for by the
  outcome correlation matrix.

### Outcome correlation matrix

The second input is the m × m correlation matrix of the outcomes, with
the outcome names as row and column names. It accounts for the
correlation between the estimated SNP-outcome associations of different
outcomes, which arises when the outcome GWAS share participants.
`read_outcome_correlation()` reads the matrix from a tab-delimited file
with a header row, in which the first column holds the outcome names.

``` r
round(R, 2)
```

    #>      CAD   IS  PAD  AAA   HF   AF   AS  CKD  T2D
    #> CAD 1.00 0.11 0.25 0.09 0.34 0.37 0.20 0.12 0.21
    #> IS  0.11 1.00 0.14 0.06 0.11 0.16 0.05 0.05 0.08
    #> PAD 0.25 0.14 1.00 0.22 0.23 0.19 0.11 0.17 0.21
    #> AAA 0.09 0.06 0.22 1.00 0.07 0.09 0.03 0.05 0.04
    #> HF  0.34 0.11 0.23 0.07 1.00 0.39 0.16 0.23 0.22
    #> AF  0.37 0.16 0.19 0.09 0.39 1.00 0.15 0.13 0.21
    #> AS  0.20 0.05 0.11 0.03 0.16 0.15 1.00 0.08 0.09
    #> CKD 0.12 0.05 0.17 0.05 0.23 0.13 0.08 1.00 0.16
    #> T2D 0.21 0.08 0.21 0.04 0.22 0.21 0.09 0.16 1.00

## Preparing the summary statistics

This section builds the input of the quick start from GWAS summary
statistics.

### Instrument selection

In the positive control analysis of the MR-MOSS paper, the instruments
were the variants associated with the exposure at P \< 5 ×
10<sup>-8</sup> that were available in the GWAS of all outcomes, clumped
at r<sup>2</sup> \< 0.001 within 10 Mb in the European samples of the
1000 Genomes Project. Palindromic variants (A/T or C/G) were removed.
Clumping can be done with PLINK, for example:

``` bash
plink --bfile 1000G_EUR --clump exposure_gwas.txt --clump-p1 5e-8 --clump-r2 0.001 --clump-kb 10000 --out exposure
```

The file given to `--clump` needs the columns `SNP` and `P` and should
contain only the variants that are available in all outcome GWAS. The
selected instruments are listed in the column `SNP` of the output file
`exposure.clumped`.

For SBP, this gave 427 instruments. Their effect size estimates,
standard errors and sample sizes in the exposure GWAS and in the nine
outcome GWAS are included in the package, with all effects given for the
same effect allele:

``` r
tutorial <- system.file("extdata", "tutorial", package = "MRMOSS")
exposure <- read.delim(file.path(tutorial, "SBP_exposure_gwas.tsv.gz"))
outcome <- read.delim(file.path(tutorial, "SBP_outcome_gwas.tsv.gz"))
head(exposure, 3)
```

    #>         SNP effect_allele other_allele    beta      se      n
    #> 1  rs307349             T            C  0.6108 0.09736 417001
    #> 2 rs2076328             T            G -0.3812 0.04887 417001
    #> 3 rs2493296             T            C  0.6267 0.07108 417001

``` r
head(outcome, 3)
```

    #>   outcome       SNP effect_allele other_allele        beta         se      n
    #> 1     CAD  rs307349             T            C 0.004841260 0.00861976 500186
    #> 2     CAD rs2076328             T            G 0.000887107 0.00579488 500186
    #> 3     CAD rs2493296             T            C 0.034700300 0.00923398 500186

``` r
outcomes <- unique(outcome$outcome)
outcomes
```

    #> [1] "CAD" "IS"  "PAD" "AAA" "HF"  "AF"  "AS"  "CKD" "T2D"

`beta` is the effect size estimate, `se` its standard error and `n` the
sample size of the GWAS. For a disease, `beta` is the log odds ratio and
`n` is the number of cases plus the number of controls. `outcome`
contains the nine outcome GWAS stacked in one table, and its column
`outcome` gives the name of the outcome. With other data, the columns of
each GWAS file are renamed to those shown here, and the outcome GWAS are
combined with `rbind()`.

### Allele alignment

The outcome associations are aligned to the effect allele of the
exposure GWAS. The sign is changed when the two alleles are swapped, and
variants whose alleles do not match are removed.

``` r
outcome <- merge(outcome, exposure[, c("SNP", "effect_allele", "other_allele")],
                 by = "SNP", suffixes = c("", "_exposure"))
same <- outcome$effect_allele == outcome$effect_allele_exposure &
  outcome$other_allele == outcome$other_allele_exposure
swapped <- outcome$effect_allele == outcome$other_allele_exposure &
  outcome$other_allele == outcome$effect_allele_exposure
outcome$beta[swapped] <- -outcome$beta[swapped]
outcome <- outcome[same | swapped, ]
c(same = sum(same), swapped = sum(swapped), removed = sum(!same & !swapped))
```

    #>    same swapped removed 
    #>    3843       0       0

In this example no sign is changed, because the files already give all
effects for the same effect allele.

### Standardization

The z-score of each association is the effect size estimate divided by
its standard error, and the standardized association is the z-score
divided by the square root of the sample size. One sample size is used
for the exposure GWAS and one for the outcome GWAS, namely the mean of
the sample sizes of the outcome GWAS. When a GWAS reports a sample size
for each variant, its largest value is used.

``` r
n1 <- max(exposure$n)
n2 <- mean(tapply(outcome$n, outcome$outcome, max))

gamma_hat <- exposure$beta / exposure$se / sqrt(n1)
outcome$standardized <- outcome$beta / outcome$se / sqrt(n2)
Gamma_hat <- sapply(outcomes, function(name) {
  d <- outcome[outcome$outcome == name, ]
  d$standardized[match(exposure$SNP, d$SNP)]
})
rownames(Gamma_hat) <- exposure$SNP
```

An instrument that is missing for an outcome has `NA` in `Gamma_hat`.
Such instruments are removed, because MR-MOSS needs every instrument for
all outcomes.

``` r
keep <- complete.cases(Gamma_hat)
prepared <- list(snp = exposure$SNP[keep], gamma_hat = gamma_hat[keep],
                 Gamma_hat = Gamma_hat[keep, , drop = FALSE], n1 = n1, n2 = n2)
sum(!keep)
```

    #> [1] 0

Here no instrument is removed, and the list is the same as the input of
the quick start:

``` r
all.equal(prepared, data)
```

    #> [1] TRUE

To keep the input for later use, it can be saved in the file format of
`read_mrmoss_summary_stats()`. The file is written to a temporary
directory here.

``` r
outcome_columns <- prepared$Gamma_hat
colnames(outcome_columns) <- paste0("beta_outcome_", colnames(outcome_columns))
input <- data.frame(exposure[keep, c("SNP", "effect_allele", "other_allele")],
                    exposure_sample_size = n1, outcome_sample_size = n2,
                    beta_exposure = prepared$gamma_hat, outcome_columns,
                    check.names = FALSE)

input_file <- file.path(tempdir(), "SBP_input.tsv")
write.table(input, input_file, sep = "\t", quote = FALSE, row.names = FALSE)
all.equal(read_mrmoss_summary_stats(input_file), prepared)
```

    #> [1] TRUE

## Estimating the outcome correlation matrix

The correlation matrix is estimated from the z-scores of variants that
are not associated with any of the outcomes. In the MR-MOSS paper, these
are the variants with P \> 10<sup>-5</sup> for every outcome, and the
positive control analysis used HapMap 3 variants outside the major
histocompatibility complex region. `estimate_outcome_correlation()`
takes the matrix of their z-scores, with variants in rows and outcomes
in columns.

Genome-wide summary statistics are too large to be included in the
package. For illustration, the code below simulates the z-scores of
20,000 variants from the correlation matrix `R` of the positive control
analysis. With real data, `z` holds the z-scores of the variants that
are available for all outcomes, and all z-scores of a variant refer to
the same allele.

``` r
set.seed(1)
z <- matrix(rnorm(20000 * 9), ncol = 9) %*% chol(R)
colnames(z) <- colnames(R)

p <- 2 * pnorm(-abs(z))
null <- rowSums(p > 1e-5) == ncol(z)
R_hat <- estimate_outcome_correlation(z[null, ])
max(abs(R_hat - R))
```

    #> [1] 0.01724144

The estimate has the outcome names as row and column names and can be
passed to `fit_mrmoss()`. It can be saved as follows and read again with
`read_outcome_correlation()`:

``` r
R_file <- file.path(tempdir(), "R_hat.tsv")
write.table(data.frame(outcome = rownames(R_hat), R_hat, check.names = FALSE), R_file,
            sep = "\t", quote = FALSE, row.names = FALSE)
all.equal(read_outcome_correlation(R_file), R_hat)
```

    #> [1] TRUE

## Fitting the model

``` r
fit <- fit_mrmoss(prepared, R)
```

The model is fitted with `R`, the correlation matrix of the positive
control analysis, and not with the simulated `R_hat`. `fit_mrmoss()`
estimates the parameters by maximum likelihood with the PX-EM algorithm.
The rows and columns of `R` are matched to the columns of `Gamma_hat` by
name.

For the likelihood ratio tests, the model is fitted without restriction,
with the causal effect on each outcome fixed at zero in turn, and with
all causal effects fixed at zero. With m outcomes this requires m + 2
fits, so the computation time increases with the number of outcomes.

## Results

### Outcome-specific tests

``` r
outcome_lrt(fit)
```

    #>   outcome        beta         lrt      p_value
    #> 1     CAD 0.153595163 167.8381836 2.194553e-38
    #> 2      IS 0.069925785  90.8651710 1.538032e-21
    #> 3     PAD 0.107103159 136.3808352 1.647075e-31
    #> 4     AAA 0.003265526   0.1584371 6.905995e-01
    #> 5      HF 0.097754326 125.3192460 4.333150e-29
    #> 6      AF 0.211002756 249.3104757 3.670819e-56
    #> 7      AS 0.055369155  37.3352274 9.947150e-10
    #> 8     CKD 0.063996158  54.0572521 1.947321e-13
    #> 9     T2D 0.119234510  59.6497850 1.133316e-14

`beta` is the estimated causal effect of the exposure on the outcome,
`lrt` the likelihood ratio statistic, which is compared with a
chi-square distribution with one degree of freedom, and `p_value` its P
value. The estimates are on the standardized scale of the model, in
which the exposure and the outcomes have variance one. For a disease, a
positive `beta` means that a higher level of the exposure increases the
risk of the disease.

With the Bonferroni threshold of 0.05/9, the outcome-specific tests are
significant for all outcomes except `AAA`, with positive estimates.

### Global test

``` r
global_lrt(fit)
```

    #>   df      lrt      p_value
    #> 1  9 476.3893 6.507402e-97

The global test assesses whether the causal effects on all outcomes are
zero. Its degrees of freedom equal the number of outcomes. This P value
is reported in Supplementary Table 7 of the paper for SBP with
instruments selected at P \< 5 × 10<sup>-8</sup>.

### Tests for sets of outcomes

`subset_lrt()` tests whether the causal effects on a prespecified set of
outcomes are all zero, with the effects on the other outcomes
unrestricted. The sets are given as a named list of outcome names:

``` r
sets <- list(cardiac = c("CAD", "HF", "AF", "AS"),
             vascular = c("IS", "PAD", "AAA"),
             metabolic_renal = c("CKD", "T2D"))
subset_lrt(fit, sets)
```

    #>            subset df       lrt      p_value
    #> 1         cardiac  4 355.64879 1.057482e-75
    #> 2        vascular  3 205.56085 2.651776e-44
    #> 3 metabolic_renal  2  99.16211 2.932392e-22

The degrees of freedom equal the number of outcomes in the set. When the
sets are the diseases of each disease domain, this is the disease-domain
test of the paper. Each set requires one additional fit of the model.

In the phenome-wide application of the paper, the global test, the
disease-domain tests and the outcome-specific tests were considered
significant at P \< 0.05, P \< 0.05/K and P \< 0.05/m, respectively,
where K is the number of disease domains and m is the number of
outcomes.

## Reproducing the global tests of the positive control analysis

`inst/extdata/positive_control` contains the input of the ten
combinations of exposure and threshold in the positive control analysis.
The exposures are LDL cholesterol (`LDL`), SBP (`SBP`), lifetime smoking
(`SMOKING`), HbA1c (`HBA1C`) and lipoprotein(a) (`LPA`), with
instruments selected at P \< 5 × 10<sup>-8</sup> and at P \< 5 ×
10<sup>-7</sup>. The following script fits the ten combinations and
prints the global P values of MR-MOSS (`reproduced_p`) next to the
values reported in Supplementary Table 7 of the paper (`published_p`).

``` r
source(system.file("scripts", "reproduce_positive_control.R", package = "MRMOSS"))
```

    #>  exposure threshold instruments published_p reproduced_p
    #>       LDL     5e-08         307    1.26e-74     1.26e-74
    #>       SBP     5e-08         427    6.51e-97     6.51e-97
    #>   SMOKING     5e-08         125    2.94e-23     2.94e-23
    #>     HBA1C     5e-08         387    3.96e-61     3.96e-61
    #>       LPA     5e-08          42    4.22e-26     4.22e-26
    #>       LDL     5e-07         367    1.27e-78     1.27e-78
    #>       SBP     5e-07         512   2.29e-109    2.29e-109
    #>   SMOKING     5e-07         189    5.38e-25     5.38e-25
    #>     HBA1C     5e-07         450    1.65e-69     1.65e-69
    #>       LPA     5e-07          52    3.11e-26     3.11e-26

## Error messages

| Message | Cause |
|----|----|
| `Missing columns: ...` | The file is not tab-delimited, or a required column is missing or has a different name. |
| `No beta_outcome_<name> columns found` | No column name starts with `beta_outcome_`. |
| `exposure_sample_size must be one positive value for all instruments` | The column has a missing value or differs between rows. The same message exists for `outcome_sample_size`. |
| `gamma_hat and Gamma_hat must have the same number of instruments` | The length of `gamma_hat` differs from the number of rows of `Gamma_hat`. |
| `Associations must be finite` | `gamma_hat` or `Gamma_hat` contains missing values. Remove the instruments that are not available for all outcomes and check the sample sizes. |
| `Expecting a single value: ...` | `n1` or `n2` is missing or holds more than one value. Use one sample size for each GWAS. |
| `R must have the outcome names of Gamma_hat as row and column names` | The row and column names of `R` differ from the column names of `Gamma_hat`. |
| `R must be a correlation matrix` | `R` is not symmetric, or its diagonal elements are not one. |
| `R must be positive definite` | `R` has an eigenvalue that is not positive. `estimate_outcome_correlation()` returns a positive definite matrix. |
| `subsets must be a named list` | The sets are not given as a list with a name for each set. |
| `Unknown outcome names in subsets` | A set contains a name that is not an outcome of the fit. |

## Questions

Questions and bug reports can be posted at
<https://github.com/YunlongCao/MRMOSS/issues>.
