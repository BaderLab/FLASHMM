#' Fit Linear Mixed-Effects Models from Summary-Level Data
#'
#' @description
#' \code{lmm} fits a linear mixed-effects model (LMM) to one or many responses using only summary-level data
#' (\eqn{X^TX}, \eqn{X^Ty}, \eqn{Z^TX}, \eqn{Z^Ty}, \eqn{Z^TZ}, \eqn{y^Ty} and \eqn{n}) instead of the individual-level data.
#' The fixed effects and variance components are estimated by restricted maximum likelihood (REML) or maximum likelihood (ML)
#' using the Fisher scoring algorithm. The computational cost does not depend on the number of samples once the summary-level data are available.
#'
#' For each response (feature), the model is
#' \deqn{y = X\beta + Z_1 b_1 + \cdots + Z_k b_k + \epsilon,}{y = X beta + Z_1 b_1 + ... + Z_k b_k + e,}
#' where \eqn{\beta} is the vector of fixed effects, \eqn{b_i \sim N(0, \sigma^2_i I_{d_i})} are the random effects of the \eqn{i}-th component, and
#' \eqn{\epsilon \sim N(0, \sigma^2_0 I_n)} is the residual error. Denote \eqn{\theta_i = \sigma_i^2}, \eqn{i = 0, 1, \ldots, k}, the parameters of the variance components.
#'
#' @param XX \eqn{X^TX}, a \eqn{p \times p}{p x p} matrix, where \eqn{X} is the \eqn{n \times p}{n x p} design matrix for the fixed effects.
#' @param XY \eqn{X^TY^T}, a \eqn{p \times m}{p x m} matrix, where \eqn{Y = [y_1, \ldots, y_m]^T} is the \eqn{m \times n}{m x n} features-by-samples matrix of responses
#' (e.g., a genes-by-cells expression matrix). For a single response, \eqn{m = 1}.
#' @param ZX \eqn{Z^TX}, where \eqn{Z = [Z_1, \ldots, Z_k]} is the \eqn{n \times q}{n x q} design matrix for the \eqn{k} random-effects components.
#' @param ZY \eqn{Z^TY^T}, a \eqn{q \times m}{q x m} matrix.
#' @param ZZ \eqn{Z^TZ}, a \eqn{q \times q}{q x q} matrix.
#' @param Ynorm a vector of length \eqn{m} of squared Euclidean norms of the responses, \eqn{(\|y_1\|^2, \ldots, \|y_m\|^2)}, i.e., \code{rowSums(Y*Y)}.
#' @param n the number of samples (observations), i.e., \code{nrow(X)}.
#' @param d a vector \eqn{(d_1, \ldots, d_k)}, where \eqn{d_i} is the number of columns of \eqn{Z_i}, so that \code{q = sum(d) = ncol(Z)}.
#' Defaults to \code{ncol(ZZ)}, i.e., a single random-effects component.
#' @param summarydata a list of the summary-level data with components \code{XX}, \code{XY}, \code{ZX}, \code{ZY}, \code{ZZ}, \code{Ynorm} and \code{n},
#' as returned by \code{\link{computeSS}} or by a model fitted with \code{output.SS = TRUE}.
#' If supplied, the arguments \code{XX}, \code{XY}, \code{ZX}, \code{ZY}, \code{ZZ}, \code{Ynorm} and \code{n} are ignored.
#' @param method a character string, either \code{"REML"} (default) or \code{"ML"}, specifying the estimation method.
#' Use \code{"ML"} when the likelihoods of models with different fixed effects are compared by \code{\link{lrtest}}.
#' @param theta0 a vector of initial values of the variance components, \eqn{(\theta_1, \ldots, \theta_k, \theta_0)}, where \eqn{\theta_0} is the residual variance.
#' If \code{NULL} (default), the random-effects variances start at zero and the residual variance at the ordinary least-squares estimate.
#' @param max.iter the maximum number of Fisher scoring iterations. Defaults to 50.
#' @param epsilon a positive convergence tolerance. The iterations stop when the absolute values of all first derivatives of the log-likelihood
#' with respect to the variance components are less than \code{epsilon}. Defaults to 1e-5.
#' @param LBfactor a scale factor in \eqn{(0, 1)} for refitting improperly fitted models under a constraint; see Details.
#' If \code{LBfactor <= 0}, models are not refitted. Defaults to 0.1.
#' @param output.cov a logical scalar. If \code{TRUE} (default), return the covariance matrices of the estimated fixed effects (\code{cov}), which are required by \code{\link{lmmtest}}.
#' @param output.FIM a logical scalar. If \code{TRUE}, return the Fisher information matrices of the fixed effects (\code{FIM.beta}) and of the variance components (\code{FIM.theta}),
#' which are required by \code{\link{waldtest}}. Defaults to \code{FALSE}.
#' @param output.RE a logical scalar. If \code{TRUE}, return the best linear unbiased predictions (BLUPs) of the random effects (\code{RE}). Defaults to \code{FALSE}.
#' @param output.SS a logical scalar. If \code{TRUE}, return the summary-level data (\code{summarydata}), which can be reused, e.g., by \code{\link{scoretest}}. Defaults to \code{FALSE}.
#' @param verbose a logical scalar. If \code{TRUE}, report the number of features for which the fit did not converge. Defaults to \code{FALSE}.
#'
#' @return A list with the following components, where \eqn{m} is the number of features (responses), \eqn{p} the number of fixed effects and \eqn{k} the number of random-effects components:
#'    \item{method}{the estimation method, \code{"REML"} or \code{"ML"}.}
#'    \item{epsilon}{the convergence tolerance.}
#'    \item{dlogL}{a \eqn{(k+1) \times m}{(k+1) x m} matrix of first derivatives of the log-likelihood with respect to the variance components at the estimates.}
#'    \item{logLik}{a vector of the maximized log-likelihoods (ML) or log-restricted-likelihoods (REML); see Details for the REML constant.}
#'    \item{niter}{a vector of the numbers of iterations.}
#'    \item{coef}{a \eqn{p \times m}{p x m} matrix of the estimated fixed effects (coefficients); rows are covariates and columns are features.}
#'    \item{se}{a \eqn{p \times m}{p x m} matrix of the standard errors of \code{coef}.}
#'    \item{t}{a \eqn{p \times m}{p x m} matrix of t-statistics, \code{coef/se}.}
#'    \item{p}{a \eqn{p \times m}{p x m} matrix of two-sided p-values of the t-tests.}
#'    \item{df}{the residual degrees of freedom of the t-tests, \eqn{n - p}.}
#'    \item{cov}{a \eqn{p \times p \times m}{p x p x m} array of the covariance matrices of \code{coef}, or \code{NULL} if \code{output.cov = FALSE}.}
#'    \item{d}{the numbers of columns of the random-effects design matrices, \eqn{(d_1, \ldots, d_k)}.}
#'    \item{theta}{a \eqn{(k+1) \times m}{(k+1) x m} matrix of the estimated variance components, with rows \code{var1}, ..., \code{vark} for the random effects and \code{var0} for the residual.}
#'    \item{se.theta}{a matrix of the standard errors of \code{theta}.}
#'    \item{thetaRE}{the variance components of the random effects, \code{theta[1:k, ]}.}
#'    \item{thetaRes}{the residual variance, \code{theta[k+1, ]}.}
#'    \item{varRatioLB}{the lower bound of the variance ratios \eqn{\theta_i/\theta_0}, equal to \eqn{-1/\lambda_{\max}}{-1/lambda_max}, where \eqn{\lambda_{\max}}{lambda_max} is the largest eigenvalue of \eqn{Z^TZ}; see Details.}
#'    \item{improperLMM}{a logical vector. \code{TRUE} indicates that the Fisher information matrix of the variance components was not positive definite at the unconstrained estimates, so the model was improperly fitted.}
#'    \item{notconverge}{a logical vector. \code{TRUE} indicates that the fit did not converge, i.e., \code{any(abs(dlogL) > epsilon)}.}
#'    \item{FIM.beta}{a \eqn{p \times p \times m}{p x p x m} array of the Fisher information matrices of the fixed effects, \eqn{X^TV^{-1}X}, where \eqn{V} is the covariance matrix of \eqn{y}; \code{NULL} unless \code{output.FIM = TRUE}.}
#'    \item{FIM.theta}{a \eqn{(k+1) \times (k+1) \times m}{(k+1) x (k+1) x m} array of the Fisher information matrices of the variance components,
#'    \eqn{-E[\partial^2 \log L/\partial\theta\partial\theta^T]}{-E[d^2 logL/(d theta d theta')]}; \code{NULL} unless \code{output.FIM = TRUE}.}
#'    \item{RE}{a \eqn{q \times m}{q x m} matrix of the BLUPs of the random effects; \code{NULL} unless \code{output.RE = TRUE}.}
#'    \item{summarydata}{the summary-level data; \code{NULL} unless \code{output.SS = TRUE}.}
#'
#' @details
#' \strong{Negative variance components.}
#' The parameters of variance components \eqn{\theta_i}, \eqn{i = 1, \ldots, k}, are not constrained to be non-negative.
#' The model only requires the covariance matrix \eqn{V = \theta_1 Z_1Z_1^T + \cdots + \theta_k Z_kZ_k^T + \theta_0 I_n}{V = theta_1 Z_1 Z_1' + ... + theta_k Z_k Z_k' + theta_0 I_n} to be positive definite,
#' which holds whenever \eqn{\theta_i/\theta_0 > -1/\lambda_{\max}}{theta_i/theta_0 > -1/lambda_max} for all \eqn{i}, where \eqn{\lambda_{\max}}{lambda_max} is the largest eigenvalue of \eqn{Z^TZ}; this lower bound is returned as \code{varRatioLB}.
#' For a model with one random-effects component, this condition is also necessary.
#' A zero variance component is therefore an interior point of the parameter space, not a boundary point, so the likelihood ratio, Wald and score tests of
#' \eqn{H_0: \theta_i = 0} (see \code{\link{lrtest}}, \code{\link{waldtest}} and \code{\link{scoretest}}) have the usual chi-square null distributions.
#'
#' \strong{Constrained refit.}
#' For a feature (response) whose fit is improper (\code{improperLMM = TRUE}), or whose fit has not converged with some \eqn{\theta_i/\theta_0 \le} \code{varRatioLB},
#' the model is refitted with the constraint \eqn{\theta_i/\theta_0 >} \code{LBfactor * varRatioLB} if \code{LBfactor > 0}.
#' If \code{LBfactor <= 0}, the model is not refitted.
#'
#' \strong{REML log-likelihood.}
#' For \code{method = "REML"}, \code{logLik} omits the constant \eqn{-\frac{1}{2}\log|X^TX|}{-log|X'X|/2} that \code{\link[stats]{logLik.lm}} and \code{lme4} include.
#' REML log-likelihoods are therefore comparable between models with the same fixed-effects design matrix \eqn{X}, but not between models with different fixed effects.
#' ML log-likelihoods include all constants.
#'
#' @references
#' Xu, C., Pouyabahar, D., Voisin, V. et al. FLASH-MM: fast and scalable single-cell differential expression analysis using linear mixed-effects models.
#' \emph{Nature Communications} 17, 2384 (2026). \doi{10.1038/s41467-026-69063-2}
#'
#' @seealso \code{\link{flashmm}} and \code{\link{lmmfit}} for fitting from individual-level data;
#' \code{\link{computeSS}} for computing the summary-level data;
#' \code{\link{lmmtest}}, \code{\link{lrtest}}, \code{\link{waldtest}} and \code{\link{scoretest}} for hypothesis testing.
#'
#' @importFrom MASS ginv
#' @importFrom stats pt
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
#' #Fit LMM from summary-level data computed manually
#' n <- nrow(X)
#' XX <- t(X)%*%X
#' XY <- t(Y%*%X)
#' ZX <- t(Z)%*%X
#' ZY <- t(Y%*%Z)
#' ZZ <- t(Z)%*%Z
#' Ynorm <- rowSums(Y*Y)
#' fit <- lmm(XX, XY, ZX, ZY, ZZ, Ynorm = Ynorm, n = n, d = d)
#'
#' #Fit LMM from summary-level data computed by computeSS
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

##s: sigma square or theta
for (jy in which(Ynorm > 0)) {
	if (is.null(theta0)) {
		s <- c(rep(0, k), yry[jy]/(n-p))
	} else s <- theta0

	##unbounded
	vest <- varest(ZZres, zrz, zryj = zry[, jy], yryj = yry[jy], n = n, d = d, s = s, pres = pres, LB = -Inf, max.iter = max.iter, epsilon = epsilon)
	niter[jy] <- vest$iter
	improperLMM[jy] <- any(eigen(vest$FIM)$values < 1e-12)

	##bounded
	##Refit the improper model that is misspecified, fails to converge,
	##Note that, if all ratios > varRatioLB, FIM is positive-definite.
	LB <- varRatioLB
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
##M0*D
M <- sweep(M, 2, STATS = rep(sr, times = d), FUN = "*")
##Use Sherman-Morrison-Woodbury formula if p >> q
##xvx <- XXinv + xxz%*%(ginv(diag(sum(d)) - M%*%(ZX%*%xxz))%*%(M%*%t(xxz)))
xvx <- XX - t(ZX)%*%M%*%ZX
if (output.FIM) FIMbeta[,,jy] <- (xvx + t(xvx))/(2*s[k+1])
xvx <- ginv(xvx)
xvy <- XY[, jy] - t(ZX)%*%(M%*%ZY[, jy])
	b <- xvx%*%xvy
	covbj <- (xvx + t(xvx))*(s[k+1]/2)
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

notconverge <- apply(abs(dlogL) > epsilon, 2, any)

if (verbose) {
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



#' An internal function to estimate variance components for one feature (gene).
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
#' first partial derivatives of log-likelihood (dl),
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
    direct <- invFIM%*%dl
    s0 <- s + direct
    sr0 <- s0[1:k]/s0[k+1]
    if (any(sr0 < LB)){
    		##reduced step
    		dd <- direct[1:k] - LB*direct[k+1]
    		step <- -(s[1:k] - LB*s[k+1])/dd
    		step <- 0.9*min(1, step[dd < 0])
    		s <- s + step*direct
    } else s <- s0

    sr <- s[1:k]/s[k+1]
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

##update fs (not dl) using new s.
    fs <- matrix(NA, k+1, k+1)

    yRZ <- t(zryj)%*%M
    ZVZ <- ZZres%*%M0
    ZV2Z <- ZVZ%*%M0

    mi <- 0
    for (i in 1:k){
    	ik <- (mi+1):(mi+d[i])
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

invFIM <- ginv(fs)

##log(det(M0))
qrM0 <- qr(M0)
logdetM0 <- sum(log(abs(diag(qrM0$qr))))

list(s = c(s), sr = sr, dl = dl, iter = iter, invFIM = invFIM, FIM = fs, logdetM0 = logdetM0)
}

