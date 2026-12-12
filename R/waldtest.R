#' Wald Test
#'
#' @description Wald test for testing a subset of fixed effects (beta) and/or variance components of random effects (theta) based on the asymptotic chi-square distribution.
#' Note that the asymptotic chi-square Wald tests for random-effects variances are often anti-conservative for the following reasons: (1) they ignore uncertainty in the variance estimates, and (2) the effective sample size is determined by the number of clusters rather than the total number of observations.
#'
#' @param fit model object fitted by \code{\link{flashmm}}, \code{\link{lmmfit}} or \code{\link{lmm}} with output.FIM = TRUE.
#' @param index.beta indices of beta (fixed-effects or coefficients) being tested.
#' @param index.theta, indices of theta (variance components) being tested.
#' @param contrast.beta a matrix with columns corresponding to contrasts of the fixed-effects being tested. The contrast matrix has the same number of rows as the coefficient matrix, fit$coef.
#' index.beta is ignored if contrast.beta is not NULL. If both index.beta and contrast.beta are NULL, test either only the random effects or both fixed and random effects (the default), depending on index.theta and contrast.theta.
#' @param contrast.theta a matrix with columns corresponding to contrasts of the random-effects variance components being tested. The contrast matrix has the same number of rows as the variance components matrix, fit$theta.
#' index.theta is ignored if contrast.theta is not NULL.
#' @param beta.H0 the values of beta or its contrast under H0. Defaults to a vector of zeros.
#' @param theta.H0 the values of theta or its contrast under H0. Defaults to a vector of zeros.
#' @param output.p.value a logical scalar. Defaults to TRUE. If FALSE, the test p-values are not returned.
#'
#' @return A list containing the following components:
#'	  \item{contrast.beta}{contrasts of fixed-effects.}
#'	  \item{contrast.theta}{contrasts of random-effects variance components.}
#'	  \item{statistic}{the values of Wald test statistics.}
#'	  \item{df}{degrees of freedom.}
#'	  \item{p.value}{the p-values for the Wald test.}
#'
#' @importFrom MASS ginv
#' @importFrom stats pchisq
#' @import Matrix
#'
#' @seealso \code{\link{lmm}}, \code{\link{lmmfit}}, and \code{\link{flashmm}}
#'
#' @examples
#' #Generate data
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
#' fit1 <- flashmm("y", fixed = fixed1, random = random1, data = dat, method = method, output.FIM = TRUE)
#'
#' lrtest(fit1, fit0)
#'
#' #slope: beta1 = beta[2], the second coefficient
#' index.beta <- 2
#' waldtest(fit1, index.beta = index.beta)
#'
#' ##Testing the random effect of slope, x:subject
#' method <- "REML"
#' #Null model
#' fixed0 <- ~ x
#' random0 <- ~ 0 + subject
#' fit0 <- flashmm("y", fixed = fixed0, random = random0, data = dat, method = method)
#' #Full model
#' fixed1 <- fixed0
#' random1 <- list(random0, ~ 0 + x:subject)
#' fit1 <- flashmm("y", fixed = fixed1, random = random1, data = dat, method = method, output.FIM = TRUE)
#'
#' lrtest(fit1, fit0)
#'
#' #variance of random slope: theta[2]
#' index.theta <- 2
#' waldtest(fit1, index.theta = index.theta)
#'
#' ##Testing both fixed and random effects of the slope
#' index.beta <- 2
#' index.theta <- 2
#' waldtest(fit1, index.beta = index.beta, index.theta = index.theta)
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
			#contrast.theta <- diag(k)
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
		#s <- t(A)%*%fit$theta[1:k, i] - H0
		#V <- t(A)%*%ginv(fit$FIM.theta[1:k, 1:k, i])%*%A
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
