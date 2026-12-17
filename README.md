
<!-- README.md is generated from README.Rmd. Please edit that file -->

# FLASH-MM

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/FLASHMM)](https://CRAN.R-project.org/package=FLASHMM)
<!-- badges: end -->

FLASH-MM (R package **FLASHMM**) is a fast and scalable method for
fitting and testing linear mixed-effects models (LMMs) when many
responses share the same design [\[1\]](#references). It fits an LMM to
every response, such as every gene in a single-cell study or every trait
in a genetic study, and tests fixed effects and variance components with
t, likelihood ratio, Wald and score tests.

FLASHMM works from **summary-level data** rather than individual-level
data. Once the summary statistics are computed in one pass over the
data, the cost of fitting each response depends on the numbers of fixed
and random effects, not on the number of observations. This keeps run
time and memory low, and the summary statistics can be computed in
blocks for very large datasets.

Typical applications include:

- **Single-cell differential expression (DE)**, with genes as responses
  and cells nested in samples;
- **Genome-wide association studies (GWAS)**, testing each genetic
  variant, or sets of variants such as genes, while accounting for
  relatedness, with the null model fitted only once;
- Any other setting with many outcomes, clustered or repeated
  measurements and a common design, such as bulk or spatial
  transcriptomics, proteomics or longitudinal studies.

The package vignette gives a user guide, worked examples of single-cell
DE analysis and GWAS, and the methods and algorithms; see
[Installation](#installation) for how to open it. If you use FLASH-MM in
your research, please cite [\[1\]](#references).

## Model

For a response vector $y$ of $n$ observations, FLASHMM fits the LMM

$$y = X\beta + Z_1 b_1 + \cdots + Z_k b_k + \varepsilon,
\qquad b_i \sim N(0, \sigma_i^2 I), \qquad \varepsilon \sim N(0, \sigma_0^2 I),$$

where $X$ is the fixed-effects design matrix, $\beta$ the fixed effects,
$Z = [Z_1, \ldots, Z_k]$ the design matrices of $k$ random-effects
components, $\sigma_1^2, \ldots, \sigma_k^2$ the variance components of
the random effects and $\sigma_0^2$ the residual variance. The
covariance matrix of $y$ is

$$V = \sigma_1^2 Z_1 Z_1^\top + \cdots + \sigma_k^2 Z_k Z_k^\top + \sigma_0^2 I.$$

The parameters are estimated by restricted maximum likelihood (REML, the
default) or maximum likelihood (ML) with Fisher scoring, using only the
summary-level data

$$X^\top X, \quad X^\top y, \quad Z^\top X, \quad Z^\top y, \quad Z^\top Z, \quad y^\top y, \quad n.$$

With many responses $y_1, \ldots, y_m$ sharing the same design, such as
genes, $X^\top X$, $Z^\top X$ and $Z^\top Z$ are computed once, and only
$X^\top y_j$, $Z^\top y_j$ and $y_j^\top y_j$ differ between responses.
In the R functions, the variance components $\theta_i := \sigma_i^2$,
$i = 0, 1, \ldots, k$, are returned in `fit$theta`, with rows `var1`, …,
`vark` for $\sigma_1^2, \ldots, \sigma_k^2$ and `var0` for the residual
variance $\sigma_0^2$.

**Variance components may be negative.** FLASHMM does not constrain
$\theta_i = \sigma_i^2$ ($i = 1, \ldots, k$) to be non-negative; it only
requires the covariance matrix $V$ to be positive definite. This holds
whenever $\theta_i/\theta_0 > -1/\lambda_{\max}$ for all $i$, where
$\lambda_{\max}$ is the largest eigenvalue of $Z^\top Z$ (the lower
bound is returned in `fit$varRatioLB`). A zero variance component is
therefore an interior point of the parameter space, not a boundary
point. Hypothesis tests of $H_0: \sigma_i^2 = 0$ then follow the
standard asymptotic theory: the likelihood ratio, Wald and score
statistics have the usual chi-square null distributions, with degrees of
freedom equal to the number of variance components tested. No chi-square
mixtures or simulation-based reference distributions are needed, which
makes testing variance components simpler and more efficient, especially
when thousands of responses are tested.

## Functions

| Task | Function | Description |
|----|----|----|
| Model fitting | `flashmm()` | Fit LMMs from model formulas and individual-level data. |
|  | `lmmfit()` | Fit LMMs from design matrices and individual-level data. |
|  | `lmm()` | Fit LMMs from summary-level data. |
| Hypothesis testing | `lmmtest()` | t-tests of fixed effects and their contrasts. |
|  | `lrtest()` | Likelihood ratio test of fixed effects and/or variance components. |
|  | `waldtest()` | Wald test of fixed effects and/or variance components, including contrasts. |
|  | `scoretest()` | Score test of fixed effects and/or variance components; needs only the null model fit. |
|  | `settest()` | (Development version.) Joint score tests of sets of predictors added to a null model, such as SNPs in genes, or fast tests of each predictor separately. |
| Utilities | `computeSS()` | Compute summary-level data from individual-level data, in blocks if needed. |
|  | `contrast.matrix()` | Build a contrast matrix from named comparisons. |
|  | `simuRNAseq()` | Simulate multi-sample, multi-cell-type scRNA-seq data. |

`flashmm()` and `lmmfit()` are wrappers around `lmm()` that compute the
summary-level data internally. They are the easiest to use, but they
hold the individual-level data in memory. For very large datasets,
compute the summary-level data with `computeSS()` and fit the models
with `lmm()`.

## Installation

Install the released version from CRAN:

``` r
install.packages("FLASHMM")
```

Or the development version from GitHub:

``` r
# install.packages("devtools")
devtools::install_github("BaderLab/FLASHMM", build_vignettes = TRUE)
```

Open the vignette with:

``` r
vignette("FLASHMM-vignette", package = "FLASHMM")
```

## Quick start

``` r
library(FLASHMM)
```

Simulate 200 observations on 20 subjects, with a fixed slope for `x` and
a random intercept per subject:

``` r
set.seed(2026)
n <- 200
dat <- data.frame(subject = factor(sample(1:20, n, replace = TRUE)), x = rnorm(n))
b0 <- rnorm(20, sd = 0.7)
dat$y <- 0.5 + 0.3*dat$x + b0[dat$subject] + rnorm(n)
```

Fit the model with `flashmm()`. The response can be given as a column
name of `data`, a vector, or a responses-by-observations matrix.

``` r
fit <- flashmm("y", fixed = ~ x, random = ~ 0 + subject, data = dat)
fit$coef        # fixed effects
#>                     y
#> (Intercept) 0.5236311
#> x           0.3905515
fit$theta       # variance components: var1 = subject, var0 = residual
#>              y
#> var1 0.9365879
#> var0 1.1266187
lmmtest(fit)    # t-tests of the fixed effects
#>   (Intercept)_coef    x_coef (Intercept)_t      x_t (Intercept)_p          x_p
#> y        0.5236311 0.3905515      2.266725 4.585709    0.02448785 8.010666e-06
```

## Hypothesis testing

Besides the t-tests of `lmmtest()`, FLASHMM provides three
likelihood-based tests. Each can test **several fixed effects jointly**,
**variance components of the random effects**, or both at once, and each
tests all responses in one call.

| Test | Function | Input | When to use |
|----|----|----|----|
| Likelihood ratio | `lrtest(fit, fit0)` | Full and null model fits | The usual default when both models can be fitted. |
| Wald | `waldtest(fit, ...)` | Full model fit with `output.FIM = TRUE` | Tests any subset or linear contrast of parameters from a single fit. |
| Score | `scoretest(Y, X, Z, ...)` or `scoretest(summarydata = SS, ...)` | Null model estimates and the full design | Only the null model is fitted, so it is the cheapest when many candidate effects are screened, as in GWAS. |
| Score, many sets | `settest(fit0, Y, X0, Z, d, G, sets)` | Null model fit and the candidate predictors `G` | Tests many sets of new predictors (or each predictor) against one null model, much faster than calling `scoretest()` for each. |

The three tests are asymptotically equivalent and use chi-square
reference distributions. Keep these requirements in mind:

- **Fixed effects with `lrtest()`:** fit both models by ML
  (`method = "ML"`). REML likelihoods are not comparable between models
  with different fixed effects.
- **Variance components with `lrtest()`:** REML or ML can be used,
  provided both models use the same method and the same fixed-effects
  design.
- **`waldtest()`** needs the Fisher information matrices, so fit the
  full model with `output.FIM = TRUE`. Wald tests of variance components
  can be anti-conservative when there are few clusters.
- **`scoretest()`** needs the columns of `X` (and `Z`) ordered as
  `[null, tested]`. Pass the null-model estimates in `beta` and `theta`,
  with zeros in the positions being tested, and set `df` to the number
  of tested parameters.
- **`settest()`** takes the null model fit and its design `X0`, `Z`,
  plus a matrix `G` of candidate predictors and a list of `sets` of its
  columns. It returns one joint test per set and response, with degrees
  of freedom equal to the set size. With `sets = NULL`, each column of
  `G` is tested on its own.

**Testing a fixed effect.** Is the slope of `x` zero?

``` r
fit0 <- flashmm("y", fixed = ~ 1, random = ~ 0 + subject, data = dat, method = "ML")
fit1 <- flashmm("y", fixed = ~ x, random = ~ 0 + subject, data = dat, method = "ML",
                output.FIM = TRUE)

lrtest(fit1, fit0)$p.value
#>            y 
#> 7.394145e-06
waldtest(fit1, index.beta = 2)$p.value
#>            y 
#> 4.180878e-06

## Score test: beta = (null-model intercept, 0 for the slope being tested)
X <- model.matrix(~ x, data = dat)
Z <- model.matrix(~ 0 + subject, data = dat)
scoretest(dat$y, X, Z, d = ncol(Z), beta = c(fit0$coef, 0), theta = fit0$theta,
          df = 1, method = "ML", type = "fixed", verbose = FALSE)$p.value
#> [1] 1.259249e-05
```

**Testing a variance component.** Does the slope of `x` vary between
subjects? The data were simulated without a random slope, so the test
should not reject.

``` r
fit0 <- flashmm("y", fixed = ~ x, random = ~ 0 + subject, data = dat)
fit1 <- flashmm("y", fixed = ~ x, random = list(~ 0 + subject, ~ 0 + x:subject),
                data = dat, output.FIM = TRUE)

lrtest(fit1, fit0)$p.value
#>         y 
#> 0.5953647
waldtest(fit1, index.theta = 2)$p.value
#>         y 
#> 0.4966652

## Score test: theta = (subject variance, 0 for the random slope, residual variance)
Z2 <- model.matrix(~ 0 + x:subject, data = dat)
scoretest(dat$y, X, cbind(Z, Z2), d = c(ncol(Z), ncol(Z2)), beta = fit0$coef,
          theta = c(fit0$theta[1], 0, fit0$theta[2]), df = 1, method = "REML",
          type = "random", verbose = FALSE)$p.value
#> [1] 0.6479675
```

Because variance components may be negative (see [Model](#model)), a
zero variance is not on the boundary of the parameter space, so these
p-values come from the usual chi-square distribution with df = 1. See
`?lrtest`, `?waldtest` and `?scoretest` for joint tests of fixed and
random effects.

## Application 1: single-cell differential expression

In single-cell RNA-seq (scRNA-seq) data, cells from the same sample are
correlated. An LMM with a random effect per sample accounts for this,
and FLASHMM fits it to all genes at once.

**Simulate data.** `simuRNAseq()` simulates counts for 50 genes in 1,000
cells from 25 samples, 4 cell types (clusters) and 2 treatments. Six
genes are differentially expressed (DE) between treatments.

``` r
set.seed(2412)
dat <- simuRNAseq(nGenes = 50, nCells = 1000, nsam = 25, ncls = 4, ntrt = 2, nDEgenes = 6)
#> Message: the condition B is treated.
head(dat$metadata)
#>       sam cls trt libsize
#> Cell1  B1   4   B     117
#> Cell2  A6   3   A      75
#> Cell3  A2   1   A     101
#> Cell4  B8   1   B      80
#> Cell5 B11   4   B     123
#> Cell6  A4   3   A     113
dat$DEgenes
#>      gene       beta cluster
#> 45 Gene45  0.5496463       1
#> 46 Gene46  0.3652007       2
#> 47 Gene47  0.8306937       3
#> 48 Gene48 -0.9476624       3
#> 49 Gene49 -0.8751216       3
#> 50 Gene50  0.9050662       3
```

**Design and fit.** The fixed effects are library size, cell type and
the treatment effect within each cell type; samples are random effects.
The three fitting functions give identical results.

``` r
Y <- log2(dat$counts + 1)                       # genes-by-cells
fixed <- ~ 0 + log(libsize) + cls + cls:trt
random <- ~ 0 + sam
X <- model.matrix(fixed, data = dat$metadata)
Z <- model.matrix(random, data = dat$metadata)
d <- ncol(Z)

## Option 1: model formulas and cell-level data
fit1 <- flashmm(dat$counts, fixed, random, data = dat$metadata, is.counts = TRUE)
## Option 2: design matrices and cell-level data
fit2 <- lmmfit(Y, X, Z, d = d)
## Option 3: summary-level data
SS <- computeSS(X, Y, Z)
fit3 <- lmm(summarydata = SS, d = d)
identical(fit1, fit2); identical(fit2, fit3)
#> [1] TRUE
#> [1] TRUE
```

**DE genes within each cell type.** The coefficients `clsi:trtB` are the
effects of treatment B versus A in cell type *i*.

``` r
fit <- fit1
index <- grep(":", rownames(fit$coef))
out <- data.frame(
  gene = rep(colnames(fit$coef), each = length(index)),
  cluster = rep(rownames(fit$coef)[index], ncol(fit$coef)),
  coef = c(fit$coef[index, ]), t = c(fit$t[index, ]), p = c(fit$p[index, ]))
out$FDR <- p.adjust(out$p, method = "fdr")
out[out$FDR < 0.05, ]
#>       gene   cluster       coef         t            p          FDR
#> 187 Gene47 cls3:trtB  1.0193230  5.971113 3.279879e-09 3.279879e-07
#> 191 Gene48 cls3:trtB -0.8469024 -4.681093 3.250047e-06 2.166698e-04
#> 199 Gene50 cls3:trtB  0.9981295  6.534829 1.017003e-10 2.034006e-08
```

**Contrasts.** `contrast.matrix()` builds contrasts from the column
names of the design matrix, here the average treatment effect across
cell types:

``` r
contrast <- contrast.matrix(
  c(BvsA = "(cls1:trtB + cls2:trtB + cls3:trtB + cls4:trtB)/4"), colnames(X))
head(lmmtest(fit, contrast = contrast))
#>         BvsA_coef     BvsA_t    BvsA_p
#> Gene1  0.13626884  1.4753256 0.1404426
#> Gene2  0.14907532  1.4540794 0.1462409
#> Gene3 -0.03055443 -0.2900354 0.7718498
#> Gene4  0.14832802  0.9531558 0.3407436
#> Gene5 -0.17465354 -1.3918602 0.1642770
#> Gene6  0.09747653  1.1553425 0.2482287
```

**Joint test across cell types.** Does treatment change a gene’s
expression in any cell type? This tests the four `clsi:trtB`
coefficients jointly (df = 4) with all three tests.

``` r
fixed0 <- ~ 0 + log(libsize) + cls
fit0 <- flashmm(Y, fixed0, random, data = dat$metadata, method = "ML")
fit1 <- flashmm(Y, fixed, random, data = dat$metadata, method = "ML", output.FIM = TRUE)

lrt <- lrtest(fit1, fit0)
wald <- waldtest(fit1, index.beta = index)
beta <- matrix(0, nrow = ncol(X), ncol = nrow(Y))
beta[-index, ] <- fit0$coef
score <- scoretest(Y, X, Z, d = d, beta = beta, theta = fit0$theta, df = length(index),
                   method = "ML", type = "fixed", verbose = FALSE)

res <- data.frame(LRT = lrt$p.value, Wald = wald$p.value, Score = score$p.value)
res$FDR <- p.adjust(res$LRT, method = "fdr")
head(res[order(res$LRT), ])
#>                 LRT         Wald        Score          FDR
#> Gene47 2.149532e-09 8.539825e-10 4.866917e-09 1.074766e-07
#> Gene50 4.989809e-09 9.515799e-10 1.795736e-08 1.247452e-07
#> Gene48 4.443918e-08 2.641217e-08 7.237572e-08 7.406530e-07
#> Gene49 5.426536e-04 4.958601e-04 5.931084e-04 6.783170e-03
#> Gene31 2.726138e-02 2.588855e-02 2.864290e-02 2.726138e-01
#> Gene8  5.060545e-02 3.518445e-02 6.787545e-02 4.006503e-01
```

The three tests give similar p-values. The joint LRT finds four genes at
FDR \< 0.05, and the t-tests in each cell type find three. The joint
test also finds Gene49, which the t-tests miss after the FDR correction
across all 200 gene-by-cell-type tests.

## Application 2: genome-wide association study

In a GWAS, the phenotype is regressed on each genetic variant in turn,
and related individuals make the observations correlated. A random
effect for relatedness accounts for this. The score test suits GWAS
well: the null model, with covariates and the random effect but no
variant, is **fitted only once**. Each variant is then tested from the
null-model quantities and a few cross-products that involve the variant.
`settest()` computes the null-model quantities once and tests all
variants, or sets of variants, together.

**Simulate data.** 1,000 siblings in 200 families are genotyped at 1,000
independent SNPs. The phenotype depends on sex, age, five causal SNPs
and a shared family effect.

``` r
set.seed(2026)
nfam <- 200; nsib <- 5; n <- nfam*nsib; M <- 1000
maf <- runif(M, 0.05, 0.5)
fam <- rep(1:nfam, each = nsib)
## Each child inherits one allele from each parent.
parent <- function() matrix(rbinom(nfam*M, 1, rep(maf, each = nfam)), nfam, M)
inherit <- function(a1, a2) {
  s <- matrix(rbinom(n*M, 1, 0.5), n, M)
  a1[fam, ]*s + a2[fam, ]*(1 - s)
}
G <- inherit(parent(), parent()) + inherit(parent(), parent())   # n x M genotypes (0/1/2)
colnames(G) <- paste0("snp", 1:M)

causal <- c(100, 300, 500, 700, 900)
pheno <- data.frame(family = factor(fam), sex = rbinom(n, 1, 0.5), age = round(runif(n, 20, 70)))
pheno$y <- c(0.3*pheno$sex + 0.01*pheno$age + G[, causal] %*% c(0.4, -0.35, 0.3, -0.3, 0.45) +
             rnorm(nfam, sd = 0.7)[fam] + rnorm(n))
```

**Fit the null model once.** Covariates are fixed effects and families
are random effects.

``` r
Y <- t(pheno$y)                                  # 1 x n: one trait
rownames(Y) <- "y"
X0 <- model.matrix(~ sex + age, data = pheno)
Z <- model.matrix(~ 0 + family, data = pheno)
d <- ncol(Z)

fit0 <- lmmfit(Y, X0, Z, d = d, method = "ML")
fit0$theta                                       # family and residual variances
#>              y
#> var1 0.6253955
#> var0 1.2022373
```

**Score-test every SNP.** With `sets = NULL`, `settest()` tests each
column of `G` separately, with df = 1:

``` r
scan <- settest(fit0, Y, X0, Z, d = d, G = G)
head(scan, 3)
#>    set feature size df   statistic    p.value
#> 1 snp1       y    1  1 2.917306858 0.08763401
#> 2 snp2       y    1  1 0.082119730 0.77444511
#> 3 snp3       y    1  1 0.008568253 0.92624926

## Genomic inflation factor (close to 1 when the test is calibrated)
median(scan$statistic[-causal]) / qchisq(0.5, df = 1)
#> [1] 0.9014956

## SNPs passing the Bonferroni threshold
scan[scan$p.value < 0.05/M, ]
#>        set feature size df statistic      p.value
#> 100 snp100       y    1  1  28.09073 1.157590e-07
#> 300 snp300       y    1  1  30.18527 3.926809e-08
#> 500 snp500       y    1  1  21.60696 3.346345e-06
#> 700 snp700       y    1  1  35.84941 2.131727e-09
#> 900 snp900       y    1  1  75.85517 3.052526e-18
```

``` r
plot(-log10(scan$p.value), pch = 20, cex = 0.6, col = "grey40",
     xlab = "SNP", ylab = expression(-log[10](p)))
points(causal, -log10(scan$p.value[causal]), pch = 19, col = "red")
abline(h = -log10(0.05/M), lty = 2, col = "blue")
legend("topleft", c("causal SNP", "Bonferroni threshold"), pch = c(19, NA),
       lty = c(NA, 2), col = c("red", "blue"), bty = "n")
```

<img src="man/figures/README-gwas-manhattan-1.png" alt="" width="100%" />

**Check against `scoretest()` and the LRT and Wald tests.** For one SNP,
`scoretest()` on the summary-level data with the SNP appended gives the
same statistic, and the LRT and Wald tests, which fit the full model,
give nearly the same p-value:

``` r
j <- causal[1]
Xj <- cbind(X0, snp = G[, j])
s <- scoretest(summarydata = computeSS(Xj, Y, Z), d = d, beta = rbind(fit0$coef, 0),
               theta = fit0$theta, df = 1, method = "ML", type = "fixed", verbose = FALSE)
c(settest = scan$statistic[j], scoretest = unname(s$statistic))
#>   settest scoretest 
#>  28.09073  28.09073

fit1 <- lmmfit(Y, Xj, Z, d = d, method = "ML", output.FIM = TRUE)
c(score = scan$p.value[j], LRT = unname(lrtest(fit1, fit0)$p.value),
  Wald = unname(waldtest(fit1, index.beta = ncol(Xj))$p.value))
#>        score          LRT         Wald 
#> 1.157590e-07 7.601250e-08 4.870165e-08
```

**Test sets of SNPs jointly.** A gene or region may contain several
variants with small effects, none of which passes the genome-wide
threshold alone. Group the SNPs into sets, here 100 blocks of 10
consecutive SNPs, and test each set with 10 degrees of freedom:

``` r
sets <- split(colnames(G), sprintf("set%03d", rep(1:100, each = 10)))
st <- settest(fit0, Y, X0, Z, d = d, G = G, sets = sets)
st[st$p.value < 0.05/length(sets), ]
#>       set feature size df statistic      p.value
#> 10 set010       y   10 10  38.08340 3.670365e-05
#> 30 set030       y   10 10  37.37102 4.880999e-05
#> 70 set070       y   10 10  43.44522 4.139387e-06
#> 90 set090       y   10 10  79.88129 5.296761e-13
## Sets that contain a causal SNP
cset <- sprintf("set%03d", (causal - 1) %/% 10 + 1)
cset
#> [1] "set010" "set030" "set050" "set070" "set090"
```

Four of the five sets with a causal SNP pass the Bonferroni threshold,
and no other set does. Here each causal SNP has a large effect on its
own, so the single-SNP scan, which found all five, is more powerful.
Joint tests gain power when a set contains several variants with small
effects, so the two scans complement each other.

Other relatedness structures fit the same framework. For population
samples, $Z$ can hold standardized genotypes of a set of markers, so
that $ZZ^\top/M$ is the genomic relationship matrix; the cost then grows
with the number of columns of $Z$. With several traits, `Y` holds one
row per trait, and `scoretest()` and `settest()` test each variant or
set for all traits, as in expression QTL mapping.

## References

1.  Xu, C., Pouyabahar, D., Voisin, V. et al. FLASH-MM: fast and
    scalable single-cell differential expression analysis using linear
    mixed-effects models. *Nat Commun* 17, 2384 (2026).
    <https://doi.org/10.1038/s41467-026-69063-2>
