#' Likelihood Ratio Test
#'
#' @description Likelihood ratio test (LRT) for testing a subset of fixed effects (beta) and/or variance components of random effects (theta).
#' Note that the LRT for testing fixed effects must use ML fits because REML likelihoods are not comparable across models with different fixed effects.
#' REML eliminates the fixed effects by transforming the data, and the transformation depends on the fixed-effects design matrix.
#' Two models with different fixed effects are therefore fitted to two different transformed datasets, and the two likelihoods are not comparable.
#'
#' @param fit an object representing the full model fitted by \code{\link{lmm}}, \code{\link{lmmfit}}, or \code{\link{flashmm}}.
#' @param fit0 an object representing the null model fitted by \code{\link{lmm}}, \code{\link{lmmfit}}, or \code{\link{flashmm}}.
#' The null model can also be fitted by \code{\link{lm}}. In this case, let \code{fit0$logLik <- logLik(fit0)}, and specify df, degrees of freedom.
#' @param df degrees of freedom, equal to the number of fixed effects and/or variance components being tested.
#' If NULL (default), it is computed from the objects: fit and fit0. If fit0 is obtained from \code{lm}, df needs to be specified.
#' @param output.p.value a logical scalar. Defaults to TRUE. If FALSE, the test p-values are not returned.
#'
#' @return A list containing the following components:
#'	  \item{statistic}{the values of the LRT statistics.}
#'	  \item{df}{degrees of freedom.}
#'	  \item{p.value}{the p-values for the LRT.}
#'
#' @importFrom MASS ginv
#' @importFrom stats lm pchisq logLik
#' @import Matrix
#'
#' @seealso \code{\link{lmm}}, \code{\link{lmmfit}}, and \code{\link{flashmm}}
#'
#' @examples
#'
#' ##Generate data:
#' #y = beta0 + beta1*x + b0*[subject] + [b1=0]*[subject]*x + e
#' set.seed(2026)
#' n <- 200
#' ngrp <- 20
#' dat <- data.frame(
#' 	 subject = factor(sample(1:ngrp, n, replace = TRUE)),
#' 	 x = rnorm(n))
#' b0 <- rnorm(ngrp, sd = 0.7)
#' dat$y <- 0.5 + 0.1*dat$x + b0[dat$subject] + rnorm(n)
#'
#' ##Testing the fixed effect of slope, x
#' method <- "ML"
#' #Null model
#' fixed0 <- ~ 1
#' random0 <- ~ 0 + subject
#' fit0 <- flashmm("y", fixed = fixed0, random = random0, data = dat, method = method)
#' #Full model
#' fixed1 <- ~ x
#' random1 <- random0
#' fit1 <- flashmm("y", fixed = fixed1, random = random1, data = dat, method = method)
#'
#' lrtest(fit1, fit0)
#'
#' ##Testing the random effect of intercept, subject
#' #Null model (no random effect) fitted by lm
#' fit0 <- lm(y ~ x, data = dat)
#' fit0$logLik <- logLik(fit0)[1]
#' fixed1 <- ~ x
#' random1 <- ~ 0 + subject
#' fit1 <- flashmm("y", fixed = fixed1, random = random1, data = dat)
#'
#' lrtest(fit1, fit0, df = 1)
#'
#' ##Testing the random effect of slope, x:subject
#' method <- "REML"
#' fixed0 <- ~ x
#' random0 <- ~ 0 + subject
#' fit0 <- flashmm("y", fixed = fixed0, random = random0, data = dat, method = method)
#' fixed1 <- fixed0
#' random1 <- list(random0, ~ 0 + x:subject)
#' fit1 <- flashmm("y", fixed = fixed1, random = random1, data = dat, method = method)
#' all(fit1$theta > fit1$varRatioLB)
#'
#' lrtest(fit1, fit0)
#'
#' @export
lrtest <- function(fit, fit0, df = NULL, output.p.value = TRUE){
	lr <- 2*(fit$logLik - fit0$logLik)
	if (is.null(df)) df <- (nrow(fit$coef) - nrow(fit0$coef)) + (nrow(fit$theta) - nrow(fit0$theta))
	if (output.p.value) {
		pv <- pchisq(lr, df = df, lower.tail = FALSE)
	} else pv <- NULL

list(statistic = lr, df = df, p.value = pv)
}
