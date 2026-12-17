# FLASHMM 2.0.0

FLASHMM is now a general tool for fitting and testing linear mixed-effects
models (LMMs) in large-scale data, with single-cell differential expression and
genome-wide association studies (GWAS) as its main applications. The package
title and description are updated to match.

## Breaking changes

* The `metadata` argument of `flashmm()` is renamed `data`.

* The `summary_data` component of the output (with `output.SS = TRUE`) is
  renamed `summarydata`.

## New features

* `lrtest()`, `waldtest()` and `scoretest()` give likelihood ratio, Wald and
  score tests of fixed effects, variance components, or both. Because variance
  components may be negative, a zero variance lies in the interior of the
  parameter space, and the statistics follow the usual chi-square
  distributions.

* `settest()` gives joint score tests of sets of predictors added to a fitted
  null model, such as the SNPs in a gene or region, or a group of fixed
  effects. The null model is fitted once, and each set is tested from the
  summary-level data and the cross-products of its columns, for all responses
  at once. With `sets = NULL`, each predictor is tested on its own, which gives
  a fast genome-wide scan of single variants. The statistics equal those of
  `scoretest()` with `type = "fixed"`.

* `computeSS()` computes the summary-level data (`XX`, `XY`, `ZX`, `ZY`, `ZZ`,
  `Ynorm` and `n`) from individual-level data, for a response vector or matrix,
  processing large data in blocks (`nBlocks`). The new `summarydata` argument
  of `lmm()` takes this list, or the one returned by a fit with
  `output.SS = TRUE`.

* Variance components may be negative, but the ratio of each to the residual
  residual variance should be above a negative lower bound for the model to be 
  properly fitted; this bound is returned as `varRatioLB`. If the Fisher 
  information matrix of a fit is singular, or the fit does not converge and 
  a ratio is at or below `varRatioLB`, the model may be refitted with each ratio
  constrained to exceed `LBfactor * varRatioLB`. The new argument `LBfactor` of 
  `lmm()`, `lmmfit()` and `flashmm()` defaults to 0.1; with `LBfactor <= 0`, 
  models are not refitted.

* The output of `lmm()`, `lmmfit()` and `flashmm()` has new components: `d`
  (the numbers of columns of the random-effects design matrices), `thetaRE`
  (random-effect variances), `thetaRes` (residual variance), `varRatioLB`,
  `improperLMM` (fits with a singular Fisher information matrix) and
  `notconverge` (fits that did not converge).

* In `flashmm()`, `Y` can also be given as column names of `data`.

## Minor improvements and fixes

* Standard errors of fixed effects are `NA`, instead of `NaN`, when their
  estimated variance is negative.

* With `verbose = TRUE`, the convergence message reports the number of
  iterations.

* `flashmm()` no longer prints a note when `nBlocks` exceeds `nrow(Y)`.

* `sslmm()` is superseded by `computeSS()`, which gives the same result and
  also accepts a response vector.

## Documentation

* All help pages are revised, with details on the model, the summary-level
  data and the output.

* The vignette is reorganized into four sections: an introduction with a
  function table and user guide, a single-cell differential expression
  example, a GWAS example, and the methods and algorithms.

* The README is rewritten, with single-cell and GWAS examples.

# FLASHMM 1.3.0

* New function `flashmm()` fits LMMs from model formulas: `fixed` and
  `random` formulas and a data frame of cell-level metadata. Counts can be
  log-transformed with `is.counts = TRUE`.

* `lmm()` and `lmmfit()` gain the arguments `output.FIM` (return the Fisher
  information matrices of the fixed effects and variance components),
  `output.SS` (return the summary-level data) and `verbose`.

* The argument order of `lmm()` and `lmmfit()` changes: `method` now comes
  before `theta0`. Calls that pass arguments by name are unaffected.

* Features with only zero values (`Ynorm = 0`) are skipped with a warning.

* Non-convergence is reported as a message with `verbose = TRUE`, instead of
  a warning. The numbers of iterations and log-likelihoods are named by
  feature.

* The covariance matrices of the fixed effects and the random effects are
  stored only when requested (`output.cov`, `output.RE`), which saves memory.

# FLASHMM 1.2.3

# FLASHMM 1.2.2

# FLASHMM 1.2.1

# FLASHMM 1.2.0

# FLASHMM 1.1.2

# FLASHMM 1.1.1

# FLASHMM 1.1.0

# FLASHMM 1.0.0

# FLASHMM 0.1.0

* Initial CRAN submission.
