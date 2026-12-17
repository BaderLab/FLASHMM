## Submission

This is a major update of FLASHMM, from version 1.3.0 to 2.0.0.

* New functions `lrtest()`, `waldtest()`, `scoretest()` and `settest()` give
  likelihood ratio, Wald and score tests for linear mixed-effects models, and
  `computeSS()` computes the summary-level data used to fit them.
* Improper model fits are refitted under a constraint on the variance
  components, controlled by the new argument `LBfactor`.
* The package now covers general large-scale linear mixed-model analysis,
  including genome-wide association studies, as well as single-cell
  differential expression. The Title and Description are updated to match.
* Two changes are not backward compatible: the `metadata` argument of
  `flashmm()` is renamed `data`, and the `summary_data` output component is
  renamed `summarydata`. This is why the major version is increased.

Details are in NEWS.md.

## Test environments

* local macOS 12.7.6 (x86_64), R 4.6.2

## R CMD check results

0 errors | 0 warnings | 1 note

* checking HTML version of manual ... NOTE
  Skipping checking math rendering: package 'V8' unavailable

  This note comes from the local test machine, where the V8 package is not
  installed. It is not about the package.

## Reverse dependencies

There are currently no reverse dependencies on CRAN.
