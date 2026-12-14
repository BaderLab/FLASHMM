#' Wald Test
#'
#' @description
#' \code{waldtest} performs Wald tests of a subset, or linear contrasts, of the fixed effects (\eqn{\beta}) and/or variance components (\eqn{\theta}),
#' separately for each feature (response), using only the full model.
#' The test statistic is referred to a chi-square distribution whose degrees of freedom equal the number of constraints tested.
#'
#' @param fit a model fitted by \code{\link{flashmm}}, \code{\link{lmmfit}} or \code{\link{lmm}} with \code{output.FIM = TRUE}.
#' @param index.beta a vector of indices (rows of \code{fit$coef}) of the fixed effects to be tested. Ignored if \code{contrast.beta} is given.
#' @param index.theta a vector of indices (rows of \code{fit$theta}, from 1 to \eqn{k}) of the random-effects variance components to be tested. Ignored if \code{contrast.theta} is given.
#' @param contrast.beta a matrix with \code{nrow(fit$coef)} rows whose columns are the contrasts of the fixed effects to be tested.
#' @param contrast.theta a matrix with \code{nrow(fit$theta)} rows whose columns are the contrasts of the variance components to be tested.
#' @param beta.H0 the values of the tested fixed effects or their contrasts under \eqn{H_0}. Defaults to zeros.
#' @param theta.H0 the values of the tested variance components or their contrasts under \eqn{H_0}. Defaults to zeros.
#' @param output.p.value a logical scalar. If \code{TRUE} (default), return the p-values.
#'
#' @return A list with the following components:
#'	  \item{contrast.beta}{the contrast matrix of the fixed effects tested, or \code{NULL}.}
#'	  \item{contrast.theta}{the contrast matrix of the variance components tested, or \code{NULL}.}
#'	  \item{statistic}{a vector of the Wald statistics, one per feature.}
#'	  \item{df}{the degrees of freedom, i.e., the total number of columns of \code{contrast.beta} and \code{contrast.theta}.}
#'	  \item{p.value}{a vector of the p-values, or \code{NULL} if \code{output.p.value = FALSE}.}
#'
#' @details
#' For \eqn{H_0: A^T\beta = \beta_{H_0}}, the Wald statistic is \eqn{s^T(A^T F_\beta^{-1} A)^{-1}s} with \eqn{s = A^T\hat\beta - \beta_{H_0}},
#' where \eqn{F_\beta} is the Fisher information matrix \code{fit$FIM.beta}; tests of the variance components use \code{fit$FIM.theta} in the same way.
#' When both fixed effects and variance components are tested, the two statistics are added, because the Fisher information matrix is block diagonal.
#'
#' If none of \code{index.beta}, \code{index.theta}, \code{contrast.beta} and \code{contrast.theta} is given, all fixed effects and all random-effects variance components are tested jointly.
#' Otherwise, only the parameters specified are tested; e.g., giving only \code{index.beta} tests fixed effects only.
#'
#' Because FLASHMM allows negative variance components, \eqn{\theta_i = 0} is an interior point of the parameter space, so the Wald test of \eqn{H_0: \theta_i = 0} is not a boundary problem.
#' The Wald test of variance components can still be anti-conservative in small samples, because the precision of a variance estimate
#' is determined by the number of levels (e.g., subjects) of the random effect rather than by the number of observations.
#' The likelihood ratio test (\code{\link{lrtest}}) or score test (\code{\link{scoretest}}) may then be preferable.
#'
#' @seealso \code{\link{lrtest}} and \code{\link{scoretest}} for the other two classical tests;
#' \code{\link{contrast.matrix}} for constructing contrasts; \code{\link{lmmtest}} for t-tests.
#'
#' @importFrom MASS ginv
#' @importFrom stats pchisq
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
#' ##Test the fixed effect of the slope, x: beta[2]
#' fit1 <- flashmm("y", fixed = ~ x, random = ~ 0 + subject, data = dat,
#'                 method = "ML", output.FIM = TRUE)
#' waldtest(fit1, index.beta = 2)
#'
#' ##Test the variance of the random slope, x:subject: theta[2]
#' fit1 <- flashmm("y", fixed = ~ x, random = list(~ 0 + subject, ~ 0 + x:subject),
#'                 data = dat, method = "REML", output.FIM = TRUE)
#' waldtest(fit1, index.theta = 2)
#'
#' ##Test the fixed and random effects of the slope jointly (df = 2)
#' waldtest(fit1, index.beta = 2, index.theta = 2)
#'
#' ##Test H0: beta[2] = 0.1
#' waldtest(fit1, index.beta = 2, beta.H0 = 0.1)
#'
#' @export
waldtest <- function(fit, index.beta = NULL, index.theta = NULL, contrast.beta = NULL, contrast.theta = NULL, beta.H0 = NULL, theta.H0 = NULL, output.p.value = TRUE){
	stopifnot(!is.null(fit$FIM.beta) || !is.null(fit$FIM.theta))
	p <- nrow(fit$coef)
	k <- nrow(fit$theta) - 1

	##Test both beta and theta by default.
	if (is.null(contrast.beta) && is.null(contrast.theta)){
		if (is.null(index.beta) && is.null(index.theta)){
			index.beta <- 1:p
			index.theta <- 1:k
		}
	}

	##contrast for testing beta
	if (is.null(contrast.beta)){
		if (!is.null(index.beta)){
			stopifnot(max(index.beta) <= p)
			contrast.beta <- diag(p)
			colnames(contrast.beta) <- rownames(fit$coef)
			contrast.beta <- contrast.beta[, index.beta, drop = FALSE]
			}
		}

	##contrast for testing theta
	if (is.null(contrast.theta)){
		if (!is.null(index.theta)){
			stopifnot(max(index.theta) <= k)
			contrast.theta <- diag(k+1)
			colnames(contrast.theta) <- rownames(fit$theta)
			contrast.theta <- contrast.theta[, index.theta, drop = FALSE]
			}
		}

	##Wald statistics
	wtheta <- numeric(ncol(fit$theta))
	names(wtheta) <- colnames(fit$theta)
	dftheta <- 0
	wbeta <- numeric(ncol(fit$coef))
	names(wbeta) <- colnames(fit$coef)
	dfbeta <- 0

	##for beta
	A <- contrast.beta
	H0 <- beta.H0
	if (!is.null(A)){
	if (is.null(H0)) H0 <- numeric(ncol(A))
	for (i in 1:length(wbeta)){
		s <- t(A)%*%fit$coef[, i] - H0
		V <- t(A)%*%ginv(fit$FIM.beta[,,i])%*%A
		wbeta[i] <- t(s)%*%ginv(V)%*%s
		}
	dfbeta <- ncol(A)
	}

	##for theta
	A <- contrast.theta
	H0 <- theta.H0
	if (!is.null(A)){
	if (is.null(H0)) H0 <- numeric(ncol(A))
	for (i in 1:length(wtheta)){
		s <- t(A)%*%fit$theta[, i] - H0
		V <- t(A)%*%ginv(fit$FIM.theta[,, i])%*%A
		wtheta[i] <- t(s)%*%ginv(V)%*%s
		}
	dftheta <- ncol(A)
	}

st <- wtheta + wbeta
dfs <- dftheta + dfbeta
if (output.p.value) {
	pv <- pchisq(st, df = dfs, lower.tail = FALSE)
} else pv <- NULL

list(contrast.beta = contrast.beta, contrast.theta = contrast.theta, statistic = st, df = dfs, p.value = pv)
}
