#' Fitting Linear Mixed-effects Models
#'
#' @description lmm is used to fit a linear mixed-effects model (LMM) based on summary-level data. The LMM parameters are estimated by either restricted maximum likelihood (REML) or maximum likelihood (ML) method with Fisher scoring algorithm.
#'
#' @param XX \eqn{X^TX}, where \eqn{X} is a design matrix for fixed effects.
#' @param XY \eqn{(YX)^T}, where \eqn{Y} is a vector or features-by-samples matrix, \eqn{[Y_1, \ldots, Y_m]^T}, of observed responses (genes-by-cells expression matrix for scRNA-seq).
#' @param ZX \eqn{Z^TX}, where \eqn{Z = [Z_1, \ldots, Z_k]} is a design matrix for \eqn{k} random components (factors).
#' @param ZY \eqn{(YZ)^T}.
#' @param ZZ \eqn{Z^TZ}.
#' @param Ynorm \eqn{(\|Y_1\|^2, \ldots, \|Y_m\|^2)}, squared 2-norms for \eqn{m} features (row vectors of Y).
#' @param n number of samples (\eqn{nrow(X)}, \eqn{nrow(Z)}, or \eqn{ncol(Y)}).
#' @param d \eqn{(d_1, \ldots,d_k)}, where \eqn{d_i = ncol(Z_i)}, the number of columns in \eqn{Z_i}. sum(d) = ncol(Z). For the model with only one random component, d = ncol(Z).
#' @param summarydata the summary-level data, list(XX, XY, ZX, ZY, ZZ, Ynorm, n), which can be computed using the \code{\link{computeSS}} function. The summary-level data can be returned by setting output.SS=TRUE.
#' @param method a character string, either "REML" or "ML". Defaults to "REML". If ‘REML’, the model is fit using REML; otherwise, using ML.
#' @param theta0 a vector of initial values of the variance components, \eqn{(\theta_1, \ldots, \theta_k, \theta_0)}, where \eqn{\theta_i = \sigma_i^2}, the \eqn{i}-th variance component. \eqn{\theta_0 = \sigma^2}, the variance component of residual error.
#' @param max.iter the maximal number of iterations for the iterative algorithm.
#' @param epsilon positive convergence tolerance. If the absolute value of the first partial derivative of log likelihood is less than epsilon, the iterations converge.
#' @param LBfactor a number less than one, used for determining if the model is refitted using constraints when the model is improperly fitted, see details below. If LBfactor = 0 or < 0, the model is not refitted, otherwise, refitted with constraints. 0 < LBfactor < 1 recommended. LBfactor = 0.1 by default.
#' @param output.cov a logical scalar. If TRUE, output an array of the covariance matrices for the estimated coefficients, cov.beta.
#' @param output.FIM a logical scalar. If TRUE, output an array of the Fisher information matrices (FIM) for fixed effects (beta) and variance components (theta).
#' @param output.RE a logical scalar. If TRUE, output the best linear unbiased prediction (BLUP) of the random effects.
#' @param output.SS a logical scalar. If TURE, output list(XX, XY, ZX, ZY, ZZ, Ynorm, n), the summary-level data (summary statistics), which can be computed using the \code{\link{computeSS}} function.
#' @param verbose a logical scalar. If TRUE, print the number of features for which LMM fitting did not converge (abs(dlogL) > epsilon).
#'
#' @return A list containing the following components:
#'    \item{method}{the method, either REML or ML, for estimating the LMM parameters (fixed effects and variance components).}
#'    \item{epsilon}{convergence tolerance.}
#'    \item{dlogL}{first partial derivatives of log-likelihoods for each feature.}
#'    \item{logLik}{maximum log-likelihoods for ML method or maximum log-restricted-likelihood for REML method.}
#'    \item{niter}{numbers of iterations for each feature.}
#'    \item{coef}{a matrix of estimated coefficients (fixed effects or beta), each column corresponds to a feature and each row one covariate.}
#'    \item{se}{a matrix of standard errors of the estimated coefficients.}
#'    \item{t}{a matrix of t-values for the fixed effects, equal to coef/se.}
#'    \item{p}{a matrix of two-sided p-values for the t-tests of the fixed effects.}
#'    \item{df}{degrees of freedom for the t-statistics (values).}
#'    \item{cov}{a array of covariance matrices of the estimated coefficients (fixed effects).}
#'    \item{theta}{a matrix of the estimated variance components, each column corresponds to a feature and each row one variance component. The last row is the variance component of the residual error.}
#'    \item{se.theta}{standard errors of the estimated theta.}
#'    \item{thetaRE}{thetaRE = theta[1:k, ], the variance components of random effects (RE).}
#'    \item{thetaRes}{thetaRes = theta[k+1, ], the residual variance component.}
#'    \item{varRatioLB}{a lower bound of the variance ratios, \eqn{\theta_i/\theta_0}, equals to \eqn{-1/\lambda_{max}} where \eqn{\lambda_{max}} is the largest singular value of \eqn{Z^TZ}.}
#'    \item{notconverge}{a vector indicating whether the LMM is convergent or not.}
#'    \item{improperLMM}{a vector indicating whether the LMM is properly defined or not. If FALSE, the LMM is improperly defined because the covariance matrix (Fisher information matrix) is not positive-definite when the model is fitted with unconstraints.}
#'	  \item{FIM.beta}{the Fisher information matrices (FIM) for fixed effects, FIM.beta[,,i]=\eqn{X^T(Cov(Y_i)^{-1}X} for the \eqn{i}-th feature.}
#'	  \item{FIM.theta}{the Fisher information matrices (FIM) for variance components, FIM.theta[,,i]=\eqn{Var(\partial(logL_i)/\partial(\theta)) = - E[\partial^2(logL_i)/{\partial\theta\partial\theta^T}]} for the \eqn{i}-th feature}
#'    \item{RE}{a matrix of the best linear unbiased prediction (BLUP) of random effects.}
#'    \item{summarydata}{a list of the summary-level data (summary statistics).}
#'
#' @importFrom MASS ginv
#' @importFrom stats pt
#'
#' @details
#' The parameters of variance components are estimated by Fisher scoring algorithm. Negative values are allowed for the parameters.
#' A negative lower bound of the variance ratios \eqn{\theta_i/\theta_0} (the ratios of variance components of the randome effects to the variance of the residual), is given by \eqn{\text{varRatioLB} = -1/\lambda_{max}} where \eqn{\lambda_{max}} is the largest singular value of \eqn{Z^TZ}. When \eqn{\theta_i/\theta_0 > -1/\lambda_{max}}, the covariance matrix of the observed responses is well-defined (positive definite).
#' The lower bound is necessary and sufficient for LMM with one random-effects component such that the LMM is well-defined.
#'
#' When the LMM is improperly defined (the Fisher information matrix is not positive-definite) or LMM fitting doesn't converge with \eqn{\theta_i/\theta_0 < \text{varRatioLB}}, the negative lower bound,
#' if LBfactor > 0, the model will be refitted with constraints \eqn{\theta_i/\theta_0 > \text{varRatioLB}\times\text{LBfactor}}.
#' Otherwise, if LBfactor = 0 or < 0, the model will not be refitted.
#'
#' @examples
#' #Generate data: X, Y, and Z.
#' set.seed(2024)
#'
#' n <- 1e3
#' m <- 10
#' Y <- matrix(rnorm(m*n), m, n)
#' rownames(Y) <- paste0("Gene", 1:nrow(Y))
#'
#' trt <- sample(c("A", "B"), n, replace = TRUE)
#' X <- model.matrix(~ 0 + trt)
#'
#' q <- 20
#' sam <- rep(NA, n)
#' sam[trt == "A"] <- paste0("A", sample.int(q/2, sum(trt == "A"), replace = TRUE))
#' sam[trt == "B"] <- paste0("B", sample.int(q/2, sum(trt == "B"), replace = TRUE))
#' Z <- model.matrix(~ 0 + sam)
#' d <- ncol(Z)
#'
#' #Fit LMM by summary-level data
#' #Compute the summary-level data manually:
#' n <- nrow(X)
#' XX <- t(X)%*%X
#' XY <- t(Y%*%X)
#' ZX <- t(Z)%*%X
#' ZY <- t(Y%*%Z)
#' ZZ <- t(Z)%*%Z
#' Ynorm <- rowSums(Y*Y)
#' fit <- lmm(XX, XY, ZX, ZY, ZZ, Ynorm = Ynorm, n = n, d = d)
#'
#' #Compute the summary-level data using computeSS function:
#' SS <- computeSS(X, Y, Z)
#' fitss <- lmm(d = d, summarydata = SS)
#' identical(fit, fitss)
#'
#' str(fit)
#'
#' @export
lmm <- function(XX, XY, ZX, ZY, ZZ, Ynorm, n, d = ncol(ZZ), summarydata = NULL, method = c("REML", "ML"), theta0 = NULL, max.iter = 50, epsilon = 1e-5, LBfactor = 0.1, output.cov = TRUE, output.FIM = FALSE, output.RE = FALSE, output.SS = FALSE, verbose = FALSE)
{
method <- match.arg(method)

if (!is.null(summarydata)) {
	XX <- summarydata$XX
	XY <- summarydata$XY
	ZX <- summarydata$ZX
	ZY <- summarydata$ZY
	ZZ <- summarydata$ZZ
	Ynorm <- summarydata$Ynorm
	n <- summarydata$n
}

stopifnot(!any(is.na(XY)), !any(is.na(ZX)), !any(is.na(ZY)))
stopifnot(sum(d) == ncol(ZZ))

varRatioLB <- - 1/max(svd(ZZ)$d)

if (any(Ynorm <= 0)) {
	warning(sum(Ynorm <= 0), " feature(s) with only zero counts!")
}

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

niter <- rep(NA, ncol(XY))
names(niter) <- colnames(XY)
loglike <- niter
theta <- matrix(nrow = k + 1, ncol = ncol(XY), dimnames = list(paste0("var", c(1:k, 0)), colnames(XY)))
setheta <- theta
dlogL <- theta
beta <- matrix(nrow = nrow(XY), ncol = ncol(XY), dimnames = dimnames(XY))
sebeta <- beta
if (output.cov){
	covbeta <- array(dim = c(nrow(XY), nrow(XY), ncol(XY)),
		dimnames = list(rownames(XY), rownames(XY), colnames(XY)))
	} else covbeta <- NULL
if (output.FIM){
	FIMbeta <- array(dim = c(nrow(XY), nrow(XY), ncol(XY)),
		dimnames = list(rownames(XY), rownames(XY), colnames(XY)))
	FIMtheta <- array(dim = c(k+1, k+1, ncol(XY)),
		dimnames = list(rownames(theta), rownames(theta), colnames(XY)))
	} else {
	FIMbeta <- NULL
	FIMtheta <- NULL
	}
if (output.RE){
	RE <- matrix(nrow = nrow(ZY), ncol = ncol(XY), dimnames = dimnames(ZY))
	} else RE <- NULL

improperLMM <- rep(NA, ncol(XY))
names(improperLMM) <- colnames(XY)

#for (jy in 1:ncol(ZY)) {
##If Ynorm[j] = 0, the feature j has only zero counts.
##s: sigma square or theta
for (jy in which(Ynorm > 0)) {
	if (is.null(theta0)) {
		s <- c(rep(0, k), yry[jy]/(n-p))
	} else s <- theta0

	##unbounded
	vest <- varest(ZZres, zrz, zryj = zry[, jy], yryj = yry[jy], n = n, d = d, s = s, pres = pres, LB = -Inf, max.iter = max.iter, epsilon = epsilon)
	niter[jy] <- vest$iter
	#improperLMM[jy] <- any(eigen(vest$FIM)$values < 5e-16)
	improperLMM[jy] <- any(eigen(vest$FIM)$values < 1e-12)

	##bounded
	##Refit the improper model that is misspecified, fails to converge,
	##or hits a boundary/singular fit, using constraints.
	##If FIM is not positive-definite,
	##if (any(eigen(vest$FIM)$values < 0))
	##If fitting LMM doesn't converge,
	##If the variance component ratios between random effects and residuals
	##is less than or equal to varRatioLB,
	##re-estimate the variances using a negative lower bound (LB), varRatioLB*LBfactor.
	##Note that, if all ratios > varRatioLB, FIM is positive-definite.
	LB <- varRatioLB
	#condit <- improperLMM[jy]
	#condit <- improperLMM[jy] || any(vest$sr <= LB*LBfactor)
	#condit <- any(vest$sr <= LB*LBfactor)
	#condit <- (improperLMM[jy]) | (any(vest$sr <= LB))
	condit <- (improperLMM[jy]) | (any(vest$sr <= LB) && any(abs(vest$dl) > epsilon))

	if (condit && (LBfactor > 1e-8)){
		##change initial s and re-estimate s
		s0 <- vest$s
		s0[k+1] <- abs(s0[k+1])
		s0[s0 < 0] <- 0

	vest <- varest(ZZres, zrz, zryj = zry[, jy], yryj = yry[jy], n = n, d = d, s = s0, pres = pres, LB = LB*LBfactor, max.iter = max.iter, epsilon = epsilon)
	niter[jy] <- niter[jy] + vest$iter
	}

dlogL[, jy] <- vest$dl
s <- vest$s
sr <- vest$sr
invFIM <- vest$invFIM
logdet <- vest$logdetM0
loglike[jy] <- -(n-pres)*(1+log(2*pi*s[k+1]))/2 + logdet/2
if (output.FIM) FIMtheta[,,jy] <- vest$FIM

#if (max(abs(dl)) > epsilon) {
#	warningText <- paste0("The first derivatives of log likelihood for Y", jy)
#	dlText <- paste0(ifelse(abs(dl) > 1e-3,
#	round(dl, 4), format(dl, digits = 3, scientific = TRUE)), collapse = ", ")
#	warning(paste0(warningText, ": ", dlText, ", doesn't reach epsilon ", epsilon))
#	}
#

##beta = (X^TV^{-1}X)^{-1}(X^TV^{-1}y)
##xvx:= (X^TV^{-1}X)^{-1} = [X^TX - (X^TZ)M0D(Z^TX)]^{-1}
##Use Sherman-Morrison-Woodbury formula if p >> q:
##xvx:= (X^TX)^{-1} + (X^TX)^{-1}X^TZ[I_q - M0DZ^TX(X^TX)^{-1}X^TZ]^{-1}M0DZ^TX(X^TX)^{-1}
##xvy:= X^TV^{-1}y = X^Ty - (X^TZ)M0D(Z^Ty)
##
##M:= M0 = (I_q + DZ^TZ)^{-1}
#sr <- s[1:k]/s[k+1]

DZZ1 <- sweep(ZZ, 1, STATS = rep(sr, times = d), FUN = "*") + diag(sum(d))
M <- try(solve(DZZ1), silent = TRUE)
if (inherits(M, "try-error")) M <- ginv(DZZ1)
#qrM0 <- qr(M)
#logdet <- sum(log(abs(diag(qrM0$qr))))
##
##M0*D
M <- sweep(M, 2, STATS = rep(sr, times = d), FUN = "*")
##Use Sherman-Morrison-Woodbury formula if p >> q
##xvx <- XXinv + xxz%*%(ginv(diag(sum(d)) - M%*%(ZX%*%xxz))%*%(M%*%t(xxz)))
xvx <- XX - t(ZX)%*%M%*%ZX
if (output.FIM) FIMbeta[,,jy] <- (xvx + t(xvx))/(2*s[k+1])
#xvx <- ginv(XX - t(ZX)%*%M%*%ZX)
xvx <- ginv(xvx)
#if (all(diag(as.matrix(xvx)) >= 0))
	xvy <- XY[, jy] - t(ZX)%*%(M%*%ZY[, jy])
	b <- xvx%*%xvy
	covbj <- (xvx + t(xvx))*(s[k+1]/2)
	#if (output.cov) covbeta[,,jy] <- (xvx + t(xvx))*(s[k+1]/2)
	if (output.cov) covbeta[,,jy] <- covbj
	if (output.RE) RE[, jy] <- M%*%(ZY[, jy] - ZX%*%b)
	theta[, jy] <- s
	setheta[, jy] <- sqrt(diag(invFIM))
	beta[, jy] <- b
	#sebeta[, jy] <- sqrt(diag(as.matrix(covbj)))
	vb <- diag(as.matrix(covbj))
	sebeta[vb >= 0, jy] <- sqrt(vb[vb >= 0])
}

tval <- beta/sebeta
pval <- 2 * pt(-abs(tval), df = n-p)

#improperLMM <- (theta[1:k,,drop = FALSE]/rep(theta[k+1, ], each = k) <= varRatioLB)
#improperLMM <- apply(improperLMM, 2, any)
#notconverge <- which(colSums(abs(dlogL) > epsilon) > 0)
notconverge <- apply(abs(dlogL) > epsilon, 2, any)

if (verbose) {
	#warningText <- paste0("The first derivatives of log likelihood for Y", jy)
	#dlText <- paste0(ifelse(abs(dl) > 1e-3,
	#round(dl, 4), format(dl, digits = 3, scientific = TRUE)), collapse = ", ")
	#
	#dlrange <- range(apply(abs(dlogL[, notconverge, drop = FALSE]), 2, max))
	#dltext <- " features (the rows of Y)
	#for which fitting LMM doesn't converge, i.e., abs(dlogL), "
	#warning(paste0(length(notconverge), dltext,
	#dlrange[1], " ~ ", dlrange[2], ", > epsilon ", epsilon))
	dltext <- " feature(s) for which LMM fitting does not converge with abs(dlogL) > "
	if (sum(notconverge) > 0){
		message(paste0("LMM fitting failed to converge after ", max(niter), " interations for ",
		sum(notconverge), " feature(s) with abs(dlogL) > epsilon=", epsilon, "."))
	} else {
		message(paste0("LMM fitting converges for all features within ", max(niter), " iterations."))
	}
	}

##summary-level data (summary statistics)
summarydata <- NULL
if (output.SS) summarydata <- list(n=n, XX=XX, XY=XY, ZX=ZX, ZY=ZY, ZZ=ZZ, Ynorm = Ynorm)

list(method = method, epsilon = epsilon, dlogL = dlogL, logLik = loglike, niter = niter, coef = beta, se = sebeta, t = tval, p = pval, df = n-p, cov = covbeta, d = d, theta = theta, se.theta = setheta, thetaRE = theta[1:k, , drop = FALSE], thetaRes = theta[k+1, ], varRatioLB = varRatioLB, improperLMM = improperLMM, notconverge = notconverge, FIM.beta = FIMbeta, FIM.theta = FIMtheta, RE = RE, summarydata = summarydata)
}



#' A internal function to estimate variance components for one feature (gene).
#'
#' @description This function is used internally (inside lmm).
#'
#' @param ZZres Equal to t(Z)\%*\%Z for ML, otherwise, t(Z)\%*\%Z - ZX\%*\%(XXinv\%*\%t(ZX)) for REML.
#' @param zrz t(Z)\%*\%Z - ZX\%*\%(XXinv\%*\%t(ZX)).
#' @param zryj zry[, j], where zry = ZY - ZX\%*\%(XXinv\%*\%XY)
#' @param yryj yry[j], where yry = Ynorm - colSums(XY*(XXinv\%*\%XY))
#' @param n Numbers of samples (cells in scRNA-seq).
#' @param d A vector of (m1,...,mk), mi = ncol(Zi), number of columns in Zi.
#' @param s A vector of initial values of the variance components, (s1, ...,sk, s_(k+1)).
#' @param pres Equal to 0 for ML, otherwise, ncol(X) for REML.
#' @param LB The lower bound of the ratio of variance components, s_i/s_(k+1).
#' @param max.iter The maximal number of iterations.
#' @param epsilon Positive convergence tolerance.
#' @param step.tol The smallest step in the iterations, step < 1. By default, step.tol = 1e-10, (roughly 1e6*.Machine$double.eps). If step > step.tol is not true, the iterations terminate.
#'
#' @return A list consisting of
#' estimates of variance components (s),
#' first partial derivatives of log-likehood (dl),
#' number of iterations (iter),
#' inverse of Fisher information matrix (invFIM), and
#' Fisher information matrix (FIM) for the variance components.
#'
#' @importFrom MASS ginv
#'
#' @keywords internal
#'
#' @noRd
varest <- function(ZZres, zrz, zryj, yryj, n, d, s, pres, LB = -Inf, max.iter = 50, epsilon = 1e-5, step.tol = 1e-10)
{
k <- length(d)
sr <- s[1:k]/s[k+1]

#M <- solve(sweep(zrz, 1, STATS = rep(sr, times = d), FUN = "*") + diag(sum(d)))
mvar <- sweep(zrz, 1, STATS = rep(sr, times = d), FUN = "*") + diag(sum(d))
M <- try(solve(mvar), silent = TRUE)
if (inherits(M, "try-error")) M <- ginv(mvar)

if (pres > 0){
	M0 <- M
} else {
	mvar <- sweep(ZZres, 1, STATS = rep(sr, times = d), FUN = "*") + diag(sum(d))
	M0 <- try(solve(mvar), silent = TRUE)
	if (inherits(M0, "try-error")) M0 <- ginv(mvar)
    }

dl <- 100
iter <- 0
step <- 1
while ((max(abs(dl)) > epsilon)	& (iter < max.iter) & (step > step.tol)){
	iter <- iter + 1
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

    invFIM <- ginv(fs)
    #s <- s + invFIM%*%dl

    ##Reduce the step if s < LB, out of the range (the lower bound).
    ##s <- s + step*direct, 0 < step <= 1
    ##End loop if step <= step.tol
    direct <- invFIM%*%dl
    s0 <- s + direct
    sr0 <- s0[1:k]/s0[k+1]
    if (any(sr0 < LB)){
    		##reduced step
    		dd <- direct[1:k] - LB*direct[k+1]
    		step <- -(s[1:k] - LB*s[k+1])/dd
    		step <- 0.9*min(1, step[dd < 0])
    		#cat(paste0(iter, " iteration, step = ", step, "\n"))
    		s <- s + step*direct
    } else s <- s0

    sr <- s[1:k]/s[k+1]
    #M <- solve(sweep(zrz, 1, STATS = rep(sr, times = d), FUN = "*") + diag(sum(d)))
    mvar <- sweep(zrz, 1, STATS = rep(sr, times = d), FUN = "*") + diag(sum(d))
	M <- try(solve(mvar), silent = TRUE)
	if (inherits(M, "try-error")) M <- ginv(mvar)

    if (pres > 0){
    	M0 <- M
    } else {
    	mvar <- sweep(ZZres, 1, STATS = rep(sr, times = d), FUN = "*") + diag(sum(d))
    	M0 <- try(solve(mvar), silent = TRUE)
    	if (inherits(M0, "try-error")) M0 <- ginv(mvar)
    }
  }

##Recompute sigma^2, i.e., s[K+1].
##s[K+1] = y^T(R_gamma)y/n > 0 for ML
##s[K+1] = y^T(R_gamma)y/(n-p) > 0 for REML
##y^T(R_gamma)y = y^TRy - (y^TRZ)MD(Z^TRy)
##MD:=M*D, D = diag(s[i]/s[k+1])
MD <- sweep(M, 2, STATS = rep(sr, times = d), FUN = "*")
s[k+1] <- (yryj - sum(zryj*(MD%*%zryj)))/(n - pres)
s[1:k] <- sr*s[k+1]

#sr <- s[1:k]/s[k+1]
##update fs (not dl) using new s.
    fs <- matrix(NA, k+1, k+1)

    yRZ <- t(zryj)%*%M
    ZVZ <- ZZres%*%M0
    ZV2Z <- ZVZ%*%M0

    mi <- 0
    for (i in 1:k){
    	ik <- (mi+1):(mi+d[i])
    	#dl[i] <- (sum((yRZ[ik])^2)/s[k+1]^2 - sum(diag(ZVZ[ik, ik, drop = FALSE]))/s[k+1])/2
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
    #dl[i] <-  (yR2y/s[k+1]^2 - (n - pres - sum(d) + sum(diag(M0)))/s[k+1])/2

invFIM <- ginv(fs)

##log(det(M0))
qrM0 <- qr(M0)
logdetM0 <- sum(log(abs(diag(qrM0$qr))))

list(s = c(s), sr = sr, dl = dl, iter = iter, invFIM = invFIM, FIM = fs, logdetM0 = logdetM0)
}


##########
##steepest ascent (gradient ascent)
##########
