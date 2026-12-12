#' Score Test
#'
#' @description Score test for testing a subset of fixed effects (beta) and/or variance components of random effects (theta).
#'
#' @param Y a vector or features-by-samples matrix, \eqn{[Y_1, \ldots, Y_m]^T}, of responses.
#' For single-cell RNA sequencing (scRNA-seq) data, Y is a genes-by-cells gene expression matrix.
#' @param X a design matrix for fixed effects with rows corresponding to the columns of Y,
#' \deqn{X = [X_{\text{null}}, X_{\text{test}}]}
#' where
#' \eqn{X_{\text{null}}} is the design matrix of the null (baseline) model, consisting of the predictor columns in the null model, and
#' \eqn{X_{\text{test}}} is the submatrix containing the additional predictor columns being tested to determine whether they significantly improve the null model.
#' @param Z a design matrix for \eqn{k} random components (factors) with rows corresponding to the columns of Y,
#' \deqn{Z = [Z_1, \ldots, Z_k] = [Z_{\text{null}}, Z_{\text{test}}]}
#' where
#' \eqn{Z_{\text{null}}} is the random-effects design matrix in null model, while
#' \eqn{Z_{\text{test}}} is the random-effects design matrix for the random effects whose variance components are being tested.
#' @param d \eqn{(d_1, \ldots,d_k)}, where \eqn{d_i = ncol(Z_i)}, the number of columns in \eqn{Z_i}. sum(d) = ncol(Z). For the model with only one random component, d = ncol(Z).
#' @param beta the given and/or estimated fixed effects, beta = (beta_null, beta_test).
#' beta_null consists of the fixed effects of null model (nuisance parameters) that are estimated under null hypothesis (H0).
#' beta_test equals the value of beta specified by the null hypothesis (H0), e.g., beta_test = [0,...,0].
#' The order of beta_null and beta_test strictly matches the column order of the design matrix, X = [X_null, X_test].
#' @param theta the given and/or estimated variance components, theta = (thetaRE_null, thetaRE_test, thetaRes_null), where
#' thetaRE_null and thetaRes_null represent the variances of random effects (RE) and residual (Res) in the null model estimated under H0, and
#' thetaRE_test equals the value of theta specified by the null hypothesis (H0), e.g., thetaRE_test = [0,...,0].
#' The order of theta must match the column order of Z = [Z_null, Z_test]. If switch the order such that Z = [Z_test, Z_null], theta = [thetaRE_test, thetaRE_null, thetaRes_null].
#' For example, theta = rbind(thetaRE_null, thetaRE_test, thetaRes_null) = rbind(thetaRE_null, 0, ..., 0, thetaRes_null), for Z = [Z_null, Z_test].
#' theta = rbind(0, ... , 0, theta_null) for Z = [Z_test, Z_null].
#' @param df degrees of freedom, equal to the number of fixed effects and/or variance components being tested.
#' @param summarydata the summary-level data, list(XX, XY, ZX, ZY, ZZ, Ynorm, n), which can be computed using the \code{\link{computeSS}} function.
#' @param nBlocks the number of blocks into which large datasets are subdivided to reduce memory usage when computing summary statistics. The default value, nBlocks = ceiling((ncol(Y)*1e-08)*nrow(Y)), may not be adequate. If encountering the error: vector memory limit reached, you should increase the nBlocks value to avoid the issue.
#' @param method a character string, either "REML" (default) or "ML". If "REML", the model is fit using REML; otherwise, using ML.
#' @param type type of effects being tested: "fixed" (testing only fixed effects), "random" (testing only random effects), or "both" (default; testing fixed and/or random effects).
#' @param output.p.value a logical scalar. Defaults to TRUE. If FALSE, the test p-values are not returned.
#' @param verbose a logical scalar.
#'
#' @return A list containing the following components:
#'	  \item{index.beta}{indices of beta (fixed-effects or coefficients) being tested.}
#'	  \item{index.theta}{indices of theta (variance components) being tested.}
#'    \item{method}{the method, either REML or ML, for estimating the LMM parameters (fixed effects and variance components).}
#'	  \item{statistic}{the values of the score test statistics.}
#'	  \item{df}{degrees of freedom.}
#'	  \item{p.value}{the p-values for the score tests.}
#'
#' @importFrom MASS ginv
#' @importFrom stats pchisq
#' @import Matrix
#'
#' @seealso \code{\link{lmm}}, \code{\link{lmmfit}}, and \code{\link{flashmm}}
#'
#' @details
#' Given fixed effects, \eqn{\beta}, and variance components, \eqn{\theta}, compute
#' score,
#' \deqn{u=
#' \begin{bmatrix}
#' \partial(logL)/\partial\beta\\
#' \partial(logL)/\partial\theta
#' \end{bmatrix}}
#' and Fisher information matrix (FIM),
#' \deqn{V=
#' \begin{bmatrix}
#' Var(\partial logL/\partial\beta) & \mathbf{0}\\
#' \mathbf{0} & Var(\partial logL/\partial\theta)
#' \end{bmatrix}}
#' The score test statistic is given by \eqn{u^TV^{-1}u}.
#'
#' @examples
#' #Generate data.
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
#' #Score test
#' #Data: Y, X, Z
#' Y <- dat$y
#' X <- model.matrix(fixed1, data = dat)
#' Z <- model.matrix(random1, data = dat)
#' d <- ncol(Z)
#'
#' index.beta <- 2
#' beta <- numeric(ncol(X))
#' #estimated fixed effect in null model (nuisance parameter)
#' beta[-index.beta] <- fit0$coef
#' #estimated random-effects variance in null model (nuisance parameter)
#' theta <- fit0$theta
#' df <- length(index.beta)
#' type <- "fixed"
#'
#' scoretest(Y, X, Z, d = d, beta = beta, theta = theta, df = df, method = fit0$method, type = type)
#' lrtest(fit1, fit0)
#' waldtest(fit1, index.beta = index.beta)
#'
#' #Use summary-level data
#' SS <- computeSS(X, Y, Z)
#' scoretest(summarydata = SS, d = d, beta = beta, theta = theta, df = df, method = fit0$method, type = type)

#' ##Testing the random effect of slope, x:subject
#' #method <- "REML"
#' #Null model
#' fixed0 <- ~ x
#' random0 <- ~ 0 + subject
#' fit0 <- flashmm("y", fixed = fixed0, random = random0, data = dat, method = method)
#' #Full model
#' fixed1 <- fixed0
#' random1 <- list(random0, ~ 0 + x:subject)
#' fit1 <- flashmm("y", fixed = fixed1, random = random1, data = dat, method = method, output.FIM = TRUE)
#'
#' #Score test
#' #data: Y, X, Z
#' Y <- dat$y
#' X <- model.matrix(fixed1, data = dat)
#' Z1 <- model.matrix(random1[[1]], data = dat)
#' Z2 <- model.matrix(random1[[2]], data = dat)
#' Z <- cbind(Z1, Z2)
#' d <- c(ncol(Z1), ncol(Z2))
#'
#' #estimated fixed effect in null model (nuisance parameter)
#' beta <- fit0$coef
#' index.theta <- 2
#' theta <- numeric(length(d) + 1)
#' #estimated random-effects variance in null model (nuisance parameter)
#' theta[-index.theta] <- fit0$theta
#' df <- length(index.theta)
#' type <- "random"
#'
#' scoretest(Y, X, Z, d = d, beta = beta, theta = theta, df = df, method = fit0$method, type = type)
#' lrtest(fit1, fit0)
#' waldtest(fit1, index.theta = index.theta)
#'
#' ##Testing both fixed and random effects of the slope
#' #Null model
#' fixed0 <- ~ 1
#' random0 <- ~ 0 + subject
#' fit0 <- flashmm("y", fixed = fixed0, random = random0, data = dat, method = method)
#' #Full model
#' fixed1 <- ~ x
#' random1 <- list(random0, ~ 0 + x:subject)
#' fit1 <- flashmm("y", fixed = fixed1, random = random1, data = dat, method = method, output.FIM = TRUE)
#'
#' Y <- dat$y
#' X <- model.matrix(fixed1, data = dat)
#' Z1 <- model.matrix(random1[[1]], data = dat)
#' Z2 <- model.matrix(random1[[2]], data = dat)
#' Z <- cbind(Z1, Z2)
#' d <- c(ncol(Z1), ncol(Z2))
#'
#' beta <- numeric(ncol(X))
#' index.beta <- 2
#' #estimated fixed effect in null model (nuisance parameter)
#' beta[-index.beta] <- fit0$coef
#' theta <- numeric(length(d) + 1)
#' index.theta <- 2
#' #estimated random-effects variance in null model (nuisance parameter)
#' theta[-index.theta] <- fit0$theta
#' df <- length(index.beta) + length(index.theta)
#' type <- "both"
#'
#' scoretest(Y, X, Z, d = d, beta = beta, theta = theta, df = df, method = fit0$method, type = type)
#' lrtest(fit1, fit0)
#' waldtest(fit1, index.beta = index.beta, index.theta = index.theta)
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

    #FIMtheta[,,jy] <- fs
    #scoretheta[, jy] <- dl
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
	##xvx <- XXinv + xxz%*%(ginv(diag(sum(d)) - M%*%(ZX%*%xxz))%*%(M%*%t(xxz)))
	xvx <- XX - t(ZX)%*%M%*%ZX
	FIMbeta <- (xvx + t(xvx))/(2*s[k+1])
	xvy <- XY[, jy] - t(ZX)%*%(M%*%ZY[, jy])
	#scorebeta <- xvy - xvx%*%beta[, jy]
	scorebeta <- (xvy - xvx%*%beta[, jy])/s[k+1]

	st <- st + t(scorebeta)%*%ginv(FIMbeta)%*%scorebeta
	}##not random

	statistic[jy] <- st
	if (output.p.value) p.value[jy] <- pchisq(st, df = df, lower.tail = FALSE)
    }

if (!output.p.value) p.value <- NULL

list(index.beta = index.beta, index.theta = index.theta, method = method, statistic = statistic, df = df, p.value = p.value)
}
