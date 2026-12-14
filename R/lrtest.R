#' Likelihood Ratio Test
#'
#' @description
#' \code{lrtest} performs likelihood ratio tests (LRTs) of a subset of fixed effects (\eqn{\beta}) and/or variance components (\eqn{\theta}),
#' separately for each feature (response), by comparing a full model with a nested null model.
#' The test statistic, \eqn{2(\log L_1 - \log L_0)}, is referred to a chi-square distribution with \code{df} degrees of freedom.
#'
#' @param fit1 the full model fitted by \code{\link{flashmm}}, \code{\link{lmmfit}} or \code{\link{lmm}}.
#' @param fit0 the null model, nested in \code{fit1} and fitted to the same responses by \code{\link{flashmm}}, \code{\link{lmmfit}} or \code{\link{lmm}} with the same \code{method}.
#' A null model without random effects can be fitted by \code{\link[stats]{lm}}; in this case, set \code{fit0$logLik <- logLik(fit0)[1]}, fit the full model, \code{fit1}, with \code{method = "ML"}, and specify \code{df}.
#' @param df the degrees of freedom, i.e., the number of fixed effects and variance components tested.
#' If \code{NULL} (default), it is the difference in the numbers of fixed effects and variance components between \code{fit1} and \code{fit0}.
#' @param output.p.value a logical scalar. If \code{TRUE} (default), return the p-values.
#'
#' @return A list with the following components:
#'	  \item{statistic}{a vector of the LRT statistics, one per feature.}
#'	  \item{df}{the degrees of freedom.}
#'	  \item{p.value}{a vector of the p-values, or \code{NULL} if \code{output.p.value = FALSE}.}
#'
#' @details
#' \strong{ML or REML.}
#' To test fixed effects, both models must be fitted by ML (\code{method = "ML"}).
#' REML likelihoods are not comparable between models with different fixed effects, because REML removes the fixed effects by a transformation of the data
#' that depends on the fixed-effects design matrix, so the two models are fitted to different transformed data.
#' To test variance components only, with the same fixed effects in both models, either ML or REML can be used.
#' The REML log-likelihood returned by FLASHMM omits the constant \eqn{-\frac{1}{2}\log|X^TX|}{-log|X'X|/2} (see \code{\link{lmm}}),
#' so it should not be compared with the log-likelihood of an \code{lm} fit; use ML in that case.
#'
#' \strong{Testing variance components.}
#' Because FLASHMM allows negative variance components, \eqn{\theta_i = 0} is an interior point of the parameter space,
#' and the LRT statistic for \eqn{H_0: \theta_i = 0} has the usual chi-square null distribution; no chi-square mixture is needed.
#' If a variance component of the full fit is negative, check that its ratio to the residual variance exceeds \code{fit$varRatioLB}.
#'
#' @seealso \code{\link{waldtest}} and \code{\link{scoretest}} for the other two classical tests;
#' \code{\link{lmmtest}} for t-tests of single fixed effects or contrasts.
#'
#' @importFrom MASS ginv
#' @importFrom stats lm pchisq logLik
#' @import Matrix
#'
#' @examples
#' #Generate data:
#' #y = beta0 + beta1*x + b0[subject] + b1[subject]*x + e, with b1 = 0
#' set.seed(2026)
#' n <- 200
#' ngrp <- 20
#' dat <- data.frame(
#' 	 subject = factor(sample(1:ngrp, n, replace = TRUE)),
#' 	 x = rnorm(n))
#' b0 <- rnorm(ngrp, sd = 0.7)
#' dat$y <- 0.5 + 0.1*dat$x + b0[dat$subject] + rnorm(n)
#'
#' ##Test the fixed effect of the slope, x (ML fits)
#' fit0 <- flashmm("y", fixed = ~ 1, random = ~ 0 + subject, data = dat, method = "ML")
#' fit1 <- flashmm("y", fixed = ~ x, random = ~ 0 + subject, data = dat, method = "ML")
#' lrtest(fit1, fit0)
#'
#' ##Test the random intercept, subject, against a null model fitted by lm (ML fits)
#' fit0 <- lm(y ~ x, data = dat)
#' fit0$logLik <- logLik(fit0)[1]
#' fit1 <- flashmm("y", fixed = ~ x, random = ~ 0 + subject, data = dat, method = "ML")
#' lrtest(fit1, fit0, df = 1)
#'
#' ##Test the random slope, x:subject (same fixed effects, so REML can be used)
#' fit0 <- flashmm("y", fixed = ~ x, random = ~ 0 + subject, data = dat, method = "REML")
#' fit1 <- flashmm("y", fixed = ~ x, random = list(~ 0 + subject, ~ 0 + x:subject),
#'                 data = dat, method = "REML")
#' #The estimated variance of the random slope may be negative.
#' fit1$theta
#' lrtest(fit1, fit0)
#'
#' @export
lrtest <- function(fit1, fit0, df = NULL, output.p.value = TRUE){
	lr <- 2*(fit1$logLik - fit0$logLik)
	if (is.null(df)) df <- (nrow(fit1$coef) - nrow(fit0$coef)) + (nrow(fit1$theta) - nrow(fit0$theta))
	if (output.p.value) {
		pv <- pchisq(lr, df = df, lower.tail = FALSE)
	} else pv <- NULL

list(statistic = lr, df = df, p.value = pv)
}
