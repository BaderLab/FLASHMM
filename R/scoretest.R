#' Score Test
#'
#' @description
#' \code{scoretest} performs score (Rao) tests of a subset of fixed effects (\eqn{\beta}) and/or variance components (\eqn{\theta}),
#' separately for each feature (response). Only the null model needs to be fitted: the score and the Fisher information of the full model
#' are evaluated at the null estimates. This makes the score test fast when many candidate predictors are tested against one null model,
#' e.g., in genome-wide association studies.
#'
#' @param Y a numeric vector of one response, or a features-by-samples matrix of responses, \eqn{[y_1, \ldots, y_m]^T}.
#' Not needed if \code{summarydata} is given.
#' @param X the fixed-effects design matrix of the full model, with rows corresponding to the columns of \code{Y},
#' \deqn{X = [X_{null}, X_{test}],}
#' where \eqn{X_{null}} contains the columns of the null model and \eqn{X_{test}} the columns whose effects are tested.
#' The columns may be in any order, as long as \code{beta} follows the same order. Not needed if \code{summarydata} is given.
#' @param Z the random-effects design matrix of the full model, \eqn{Z = [Z_1, \ldots, Z_k]}, with rows corresponding to the columns of \code{Y}.
#' It contains the components of the null model and the components whose variances are tested, in the order of \code{theta}.
#' Not needed if \code{summarydata} is given.
#' @param d a vector \eqn{(d_1, \ldots, d_k)}, where \eqn{d_i} is the number of columns of \eqn{Z_i}, so that \code{sum(d) = ncol(Z)}.
#' @param beta a vector or \code{ncol(X)}-by-features matrix of fixed effects under \eqn{H_0}, in the column order of \code{X}:
#' the null model estimates, \eqn{\beta_{null}}, for the columns in \eqn{X_{null}} and
#' the null hypothesized values (e.g., zeros), \eqn{\beta_{H_0}} for the columns in \eqn{X_{test}} being tested.
#' Note that the pre-specified null hypothesized values can be nonzero.
#' @param theta a vector or \eqn{(k+1)}-by-features matrix of variance components under \eqn{H_0},
#' consisting of the null model estimates, \eqn{\theta_{null}}, and
#' the null hypothesized values (e.g., zeros), \eqn{\theta_{H_0}}, for the components being tested,
#' ordered as the components of \code{Z} followed by the residual variance estimated in the null model.
#' For example, with \eqn{Z = [Z_{null}, Z_{test}]},
#' \code{theta = rbind(fit0$thetaRE, \eqn{\theta_{H_0}}, fit0$thetaRes)}.
#' With \eqn{Z=[Z_{test}, Z_{null}]}, \code{theta = rbind(\eqn{\theta_{H_0}}, fit0$theta)}.
#' Note that \code{fit0$theta = rbind(fit0$thetaRE, fit0$thetaRes)}. The pre-specified null hypothesized values, \eqn{\theta_{H_0}}, can be nonzero.
#' @param df the degrees of freedom, i.e., the number of fixed effects and variance components tested.
#' @param summarydata the summary-level data of the full model, a list with components \code{XX}, \code{XY}, \code{ZX}, \code{ZY}, \code{ZZ}, \code{Ynorm} and \code{n},
#' e.g., computed by \code{\link{computeSS}}. If given, \code{Y}, \code{X} and \code{Z} are ignored.
#' @param nBlocks the number of blocks into which the rows of \code{Y} are divided when computing the summary-level data, to reduce memory usage.
#' If \code{NULL} (default), \code{nBlocks = ceiling((ncol(Y)*1e-08)*nrow(Y))}.
#' @param method a character string, \code{"REML"} (default) or \code{"ML"}: the method used to fit the null model. It determines the score and information of the variance components.
#' @param type a character string specifying which parameters are tested: \code{"fixed"} (fixed effects only), \code{"random"} (variance components only)
#' or \code{"both"} (default; fixed effects and/or variance components).
#' @param output.p.value a logical scalar. If \code{TRUE} (default), return the p-values.
#' @param verbose a logical scalar. If \code{TRUE} (default), print which parameters are tested.
#'
#' @return A list with the following components:
#'	  \item{index.beta}{the indices of the fixed effects tested.}
#'	  \item{index.theta}{the indices of the variance components tested.}
#'    \item{method}{the estimation method, \code{"REML"} or \code{"ML"}.}
#'	  \item{statistic}{a vector of the score statistics, one per feature.}
#'	  \item{df}{the degrees of freedom.}
#'	  \item{p.value}{a vector of the p-values, or \code{NULL} if \code{output.p.value = FALSE}.}
#'
#' @details
#' Given \eqn{\beta} and \eqn{\theta} under \eqn{H_0}, \code{scoretest} computes the score
#' \deqn{u=
#' \begin{bmatrix}
#' \frac{\partial\log L}{\partial\beta}\\
#' \frac{\partial\log L}{\partial\theta}
#' \end{bmatrix}}
#' and the block-diagonal Fisher information matrix
#' \deqn{F =
#' \begin{bmatrix}
#' Var\big (\frac{\partial\log L}{\partial\beta}\big ) & \mathbf{0}\\
#' \mathbf{0} & Var\big (\frac{\partial\log L}{\partial\theta}\big )
#' \end{bmatrix}}
#' of the full model. The score statistic is \eqn{u^T F^{-1} u}, which has an asymptotic chi-square distribution with \code{df} degrees of freedom under \eqn{H_0}.
#' The score of the nuisance parameters is zero at their null estimates.
#'
#' For many tests against the same null model (e.g., one test per genetic variant), fit the null model once and update only the rows and columns of the summary-level data
#' that involve the tested predictor (\code{XX}, \code{XY} and \code{ZX}).
#'
#' @seealso \code{\link{lrtest}} and \code{\link{waldtest}} for the other two classical tests; \code{\link{computeSS}} for the summary-level data.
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
#' ##Test the fixed effect of the slope, x
#' #Null model (ML)
#' fit0 <- flashmm("y", fixed = ~ 1, random = ~ 0 + subject, data = dat, method = "ML")
#'
#' #Full-model data: X = [X_null, X_test]
#' Y <- dat$y
#' X <- model.matrix(~ x, data = dat)
#' Z <- model.matrix(~ 0 + subject, data = dat)
#' d <- ncol(Z)
#'
#' #Parameters under H0: beta = (beta0_null, 0), theta = theta_null
#' beta <- c(fit0$coef, 0)
#' theta <- fit0$theta
#' scoretest(Y, X, Z, d = d, beta = beta, theta = theta, df = 1,
#'           method = fit0$method, type = "fixed")
#'
#' #The same test from summary-level data
#' SS <- computeSS(X, Y, Z)
#' scoretest(summarydata = SS, d = d, beta = beta, theta = theta, df = 1,
#'           method = fit0$method, type = "fixed")
#'
#' #Compare with LRT and Wald test
#' fit1 <- flashmm("y", fixed = ~ x, random = ~ 0 + subject, data = dat,
#'                 method = "ML", output.FIM = TRUE)
#' lrtest(fit1, fit0)
#' waldtest(fit1, index.beta = 2)
#'
#' ##Test the variance of the random slope, x:subject
#' #Null model (REML)
#' fit0 <- flashmm("y", fixed = ~ x, random = ~ 0 + subject, data = dat, method = "REML")
#'
#' #Full-model data: Z = [Z_null, Z_test]
#' X <- model.matrix(~ x, data = dat)
#' Z1 <- model.matrix(~ 0 + subject, data = dat)
#' Z2 <- model.matrix(~ 0 + x:subject, data = dat)
#' Z <- cbind(Z1, Z2)
#' d <- c(ncol(Z1), ncol(Z2))
#'
#' #Parameters under H0: theta = (theta1_null, 0, theta0_null)
#' beta <- fit0$coef
#' theta <- c(fit0$theta[1, ], 0, fit0$theta[2, ])
#' scoretest(Y, X, Z, d = d, beta = beta, theta = theta, df = 1,
#'           method = fit0$method, type = "random")
#'
#' ##Test the fixed and random effects of the slope jointly (df = 2)
#' fit0 <- flashmm("y", fixed = ~ 1, random = ~ 0 + subject, data = dat, method = "ML")
#' X <- model.matrix(~ x, data = dat)
#' beta <- c(fit0$coef, 0)
#' theta <- c(fit0$theta[1, ], 0, fit0$theta[2, ])
#' scoretest(Y, X, Z, d = d, beta = beta, theta = theta, df = 2,
#'           method = fit0$method, type = "both")
#'
#' @export
scoretest <- function(Y, X, Z, d, beta, theta, df, summarydata = NULL, nBlocks = NULL, method = c("REML", "ML"), type = c("both", "fixed", "random"), output.p.value = TRUE, verbose = TRUE)
{
method <- match.arg(method)
type <- match.arg(type)

##compute summary data
if (is.null(summarydata)){
	stopifnot(!missing(Y), !missing(X), !missing(Z))
	if (is.vector(Y)){
		Y <- t(Y)
		nBlocks <- 1
		}
	stopifnot(ncol(Y) == nrow(X), ncol(Y) == nrow(Z))

	if (is.null(nBlocks)) nBlocks <- ceiling((ncol(Y)*1e-08)*nrow(Y))
	summarydata <- computeSS(X, Y, Z, nBlocks = nBlocks)
}
XX <- summarydata$XX
XY <- summarydata$XY
ZX <- summarydata$ZX
ZY <- summarydata$ZY
ZZ <- summarydata$ZZ
Ynorm <- summarydata$Ynorm
n <- summarydata$n

beta <- as.matrix(beta)
theta <- as.matrix(theta)
stopifnot(sum(d) == ncol(ZZ), ncol(XY) == ncol(beta), ncol(XY) == ncol(theta))

##index.beta and index.theta
##indicate which beta and theta are tested.
index.beta <- apply(beta == 0, 1, all)
if (sum(index.beta) > 0) {
	index.beta <- which(index.beta)
	if (verbose) message(paste0("Testing H0: beta", paste0(index.beta, collapse = ","), " = 0"))
} else index.beta <- NULL

index.theta <- apply(theta == 0, 1, all)
if (sum(index.theta) > 0) {
	index.theta <- which(index.theta)
	if (verbose) message(paste0("Testing H0: theta", paste0(index.theta, collapse = ","), " = 0"))
} else index.theta <- NULL

if (type == "fixed") index.theta <- NULL
if (type == "random") index.beta <- NULL

##degress of freedom
##For H0: beta = constant (not zero), beta != 0 and sum(apply(beta == 0, 1, all)) = 0.
##So generally it is incorrect that
##df = sum(apply(beta == 0, 1, all)) + sum(apply(theta == 0, 1, all))
if (is.null(index.beta) && is.null(index.theta)){
	if (verbose) message("This tests whether beta and/or theta are equal to nonzero values under H0.")
}

if (df != length(index.beta) + length(index.theta)) {
	warning("df != length(index.beta) + length(index.theta). Make sure that the hypothesized values under H0 are nonzero.")
}


##lmm
p <- ncol(ZX)
k <- length(d)

XXinv <- try(chol2inv(chol(XX)), silent = TRUE)
if (inherits(XXinv, "try-error")) {
	stop("XX is not positive-definite or X is not full column rank.")
	}

##zrz:= Z^TRZ, zry:= Z^TRy, yry:= [y^TRy],
##where R = I_n - X(X^TX)^{-1}X^T.
xxz <- XXinv%*%t(ZX)
zrz <- ZZ - ZX%*%(XXinv%*%t(ZX))
zry <- ZY - ZX%*%(XXinv%*%XY)
yry <- Ynorm - colSums(XY*(XXinv%*%XY))

if (method == "REML"){
	pres <- p
	ZZres <- zrz
} else {
	pres <- 0
	ZZres <- ZZ
}

statistic <- rep(NA, ncol(XY))
names(statistic) <- colnames(XY)
p.value <- statistic

for (jy in 1:ncol(ZY)){
	s <- theta[, jy]
	sr <- s[1:k]/s[k+1]

	##score statistic
	st <- 0

	##FIM and score for variance components
	if (type != "fixed")	{
	zryj <- zry[, jy]
	yryj <- yry[jy]
	M <- solve(sweep(zrz, 1, STATS = rep(sr, times = d), FUN = "*") + diag(sum(d)))
	if (pres > 0){
		M0 <- M
	} else {
		M0inv <- sweep(ZZres, 1, STATS = rep(sr, times = d), FUN = "*") + diag(sum(d))
		M0 <- try(solve(M0inv), silent = TRUE)
		if (inherits(M0, "try-error")) M0 <- ginv(M0inv)
    }

    fs <- matrix(NA, k+1, k+1)
    dl <- rep(NA, k+1)

    yRZ <- t(zryj)%*%M
    ZVZ <- ZZres%*%M0
    ZV2Z <- ZVZ%*%M0

    mi <- 0
    for (i in 1:k){
    	ik <- (mi+1):(mi+d[i])
    	dl[i] <- (sum((yRZ[ik])^2)/s[k+1]^2 - sum(diag(ZVZ[ik, ik, drop = FALSE]))/s[k+1])/2
    	mj <- 0
    	for (j in 1:i){
    		ji <- (mj+1):(mj+d[j])
    		fs[i, j] <- sum((ZVZ[ji, ik])^2)/s[k+1]^2/2
    		fs[j, i] <- fs[i, j]
    		mj <- mj + d[j]
    	}
    	j <- k+1
    	fs[i, j] <- sum(diag(ZV2Z[ik, ik, drop = FALSE]))/s[k+1]^2/2
    	fs[j, i] <- fs[i, j]
    	mi <- mi + d[i]
    }

    i <- k+1
    fs[i, i] <- (n - pres - sum(d) + sum(t(M0)*M0))/s[k+1]^2/2
    yR2y <- yryj - sum(((t(M) + diag(sum(d)))%*%zryj)*(M%*%(rep(sr, times = d)*zryj)))
    dl[i] <-  (yR2y/s[k+1]^2 - (n - pres - sum(d) + sum(diag(M0)))/s[k+1])/2

    FIMtheta <- fs
    scoretheta <- dl

    st <- st + t(scoretheta)%*%ginv(FIMtheta)%*%scoretheta
    }##not fixed


    ##FIM and score for fixed effects
    if (type != "random"){
	DZZ1 <- sweep(ZZ, 1, STATS = rep(sr, times = d), FUN = "*") + diag(sum(d))
	M <- try(solve(DZZ1), silent = TRUE)
	if (inherits(M, "try-error")) M <- ginv(DZZ1)
	##M0*D
	M <- sweep(M, 2, STATS = rep(sr, times = d), FUN = "*")
	xvx <- XX - t(ZX)%*%M%*%ZX
	FIMbeta <- (xvx + t(xvx))/(2*s[k+1])
	xvy <- XY[, jy] - t(ZX)%*%(M%*%ZY[, jy])
	scorebeta <- (xvy - xvx%*%beta[, jy])/s[k+1]

	st <- st + t(scorebeta)%*%ginv(FIMbeta)%*%scorebeta
	}##not random

	statistic[jy] <- st
	if (output.p.value) p.value[jy] <- pchisq(st, df = df, lower.tail = FALSE)
    }

if (!output.p.value) p.value <- NULL

list(index.beta = index.beta, index.theta = index.theta, method = method, statistic = statistic, df = df, p.value = p.value)
}
