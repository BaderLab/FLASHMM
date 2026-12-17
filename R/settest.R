#' Score Tests of Sets of Predictors
#'
#' @description
#' \code{settest} performs joint score tests of sets of predictors added to a fitted null model, e.g., sets of genetic variants
#' (SNPs) in genes or regions. For each set \eqn{G_s} and each feature (response), it tests \eqn{H_0: \gamma = 0} in the model
#' \deqn{y = X\beta + G_s\gamma + Zb + \epsilon,}
#' using only the null-model fit. A set with one column gives the usual single-predictor score test,
#' so \code{settest} also performs fast genome-wide scans of single variants.
#'
#' @param fit0 the null model, fitted by \code{\link{lmmfit}}, \code{\link{lmm}} or \code{\link{flashmm}} with the fixed-effects
#' design \code{X} and the random-effects design \code{Z}. It provides the estimates \code{coef} and \code{theta},
#' and the summary-level data \code{summarydata} if it was fitted with \code{output.SS = TRUE}.
#' @param Y a numeric vector of one response, or a features-by-samples matrix of responses, the same as used to fit \code{fit0}.
#' @param X the fixed-effects design matrix of the null model, with rows corresponding to the samples (columns of \code{Y}).
#' @param Z the random-effects design matrix of the null model, \eqn{Z = [Z_1, \ldots, Z_k]}, with rows corresponding to the samples.
#' It may be a sparse matrix of class \code{dgCMatrix}, which speeds up the computation of \eqn{Z^T G}.
#' @param d a vector \eqn{(d_1, \ldots, d_k)}, where \eqn{d_i} is the number of columns of \eqn{Z_i}, so that \code{sum(d) == ncol(Z)}.
#' @param G a samples-by-predictors matrix, e.g., the genotypes of the SNPs coded as 0, 1 and 2, with rows corresponding to the samples.
#' @param sets a list of sets, each a vector of column indices or column names of \code{G}. If \code{NULL} (default), each column of
#' \code{G} is tested separately. The names of the list, if any, are used as the names of the sets.
#' @param summarydata the summary-level data of the null model, a list with components \code{XX}, \code{XY}, \code{ZX}, \code{ZY}, \code{ZZ}, \code{Ynorm} and \code{n}.
#' If \code{NULL} (default), \code{fit0$summarydata} is used if available, and otherwise it is computed by \code{\link{computeSS}}.
#'
#' @return A data frame with one row per set and feature, and the columns
#'    \item{set}{the name (or index) of the set.}
#'    \item{feature}{the name (or index) of the feature.}
#'    \item{size}{the number of predictors in the set.}
#'    \item{df}{the degrees of freedom: the rank of the information matrix \eqn{W_G} of the set, which equals \code{size}
#'    unless the predictors in the set are linearly dependent given \code{X}.}
#'    \item{statistic}{the score statistic.}
#'    \item{p.value}{the p-value, from the chi-square distribution with \code{df} degrees of freedom.}
#'
#' @details
#' Let \eqn{V = \theta_0(I + ZDZ^T)} be the covariance matrix of a response under the null model, evaluated at the null estimates,
#' \eqn{e = y - X\hat\beta} the null residuals and \eqn{G} the columns of a set. The score of \eqn{\gamma} and its efficient information are
#' \deqn{u_G = G^T V^{-1} e, \qquad W_G = G^T V^{-1} G - G^T V^{-1} X (X^T V^{-1} X)^{-1} X^T V^{-1} G,}
#' and the score statistic \eqn{u_G^T W_G^{-1} u_G} has an asymptotic chi-square distribution with \eqn{s} degrees of freedom
#' under \eqn{H_0}, where \eqn{s} is the number of columns of \eqn{G}. It equals the statistic of \code{\link{scoretest}} with
#' \code{type = "fixed"} when the columns of the set are added to the summary-level data.
#' By the Woodbury identity, \eqn{A^T V^{-1} B = \theta_0^{-1}(A^T B - A^T Z M Z^T B)} with the \eqn{q \times q} matrix
#' \eqn{M = (I + D Z^T Z)^{-1} D}, which depends only on the null model. \code{settest} computes \eqn{M} and
#' \eqn{X^T V^{-1} X} once per feature, and then needs for each set only the cross-products \eqn{G^T G}, \eqn{G^T X}, \eqn{G^T e}
#' and \eqn{Z^T G}, so its cost per set does not involve an \eqn{n \times n} matrix.
#' If \eqn{W_G} is singular, e.g., because a predictor is constant or two predictors in a set are identical,
#' its generalized inverse is used and the degrees of freedom are its rank.
#'
#' The null model may be fitted by REML or ML; \eqn{\hat\beta} is the generalized least squares estimate given the variance components in both cases.
#' Joint tests of sets complement single-predictor tests: they are more powerful when a set contains several predictors with small effects,
#' and less powerful when a single predictor in a large set has an effect.
#'
#' @seealso \code{\link{scoretest}} for score tests of fixed effects and variance components of a full model;
#' \code{\link{lmmfit}} for fitting the null model.
#'
#' @importFrom MASS ginv
#' @importFrom stats pchisq
#' @import Matrix
#'
#' @examples
#' #Simulate 100 families of 4, a covariate and 30 SNPs in 3 sets of 10
#' set.seed(2026)
#' nfam <- 100
#' n <- 4*nfam
#' dat <- data.frame(family = factor(rep(1:nfam, each = 4)), age = runif(n, 20, 70))
#' G <- matrix(rbinom(n*30, 2, 0.3), n, 30)
#' colnames(G) <- paste0("snp", 1:30)
#' #Two SNPs in set B have small effects
#' dat$y <- 0.02*dat$age + G[, 12]*0.3 - G[, 15]*0.3 +
#'          rnorm(nfam, sd = 0.7)[dat$family] + rnorm(n)
#'
#' #Null model, fitted once
#' X <- model.matrix(~ age, data = dat)
#' Z <- model.matrix(~ 0 + family, data = dat)
#' d <- ncol(Z)
#' fit0 <- lmmfit(dat$y, X, Z, d = d, output.SS = TRUE)
#'
#' #Joint tests of the sets
#' sets <- list(A = 1:10, B = 11:20, C = 21:30)
#' settest(fit0, dat$y, X, Z, d = d, G = G, sets = sets)
#'
#' #Single-SNP tests, one per column of G
#' st1 <- settest(fit0, dat$y, X, Z, d = d, G = G)
#' head(st1)
#'
#' #The same test of set B with scoretest()
#' Xs <- cbind(X, G[, sets$B])
#' SS <- computeSS(Xs, dat$y, Z)
#' scoretest(summarydata = SS, d = d, beta = c(fit0$coef, rep(0, 10)),
#'           theta = fit0$theta, df = 10, type = "fixed", verbose = FALSE)
#'
#' @export
settest <- function(fit0, Y, X, Z, d = ncol(Z), G, sets = NULL, summarydata = NULL)
{
if (is.vector(Y)) Y <- matrix(Y, nrow = 1)
if (is.vector(G)) G <- matrix(G, ncol = 1)
stopifnot(sum(d) == ncol(Z), ncol(Y) == nrow(X), nrow(X) == nrow(Z), nrow(X) == nrow(G))

if (is.null(sets)) {
  sets <- as.list(seq_len(ncol(G)))
  names(sets) <- if (is.null(colnames(G))) seq_len(ncol(G)) else colnames(G)
}
if (!is.list(sets)) stop("'sets' must be a list of column indices or names of G.")
if (is.null(names(sets))) names(sets) <- seq_along(sets)

if (is.null(summarydata)) summarydata <- fit0$summarydata
if (is.null(summarydata)) summarydata <- computeSS(X, Y, Z)
S <- summarydata

coef <- as.matrix(fit0$coef)
theta <- as.matrix(fit0$theta)
k <- length(d)
m <- nrow(Y)
stopifnot(nrow(coef) == ncol(X), ncol(coef) == m, nrow(theta) == k + 1, ncol(theta) == m)
feature <- colnames(coef)
if (is.null(feature)) feature <- rownames(Y)
if (is.null(feature)) feature <- seq_len(m)

##Quantities of the null model, once per feature
E <- t(Y) - X %*% coef  #residuals, samples-by-features
null <- lapply(seq_len(m), function(i){
  th0 <- theta[k + 1, i]
  rd <- rep(theta[1:k, i]/th0, d)
  M <- sweep(solve(diag(sum(d)) + rd*S$ZZ), 2, rd, "*")  #(I + DZ'Z)^{-1}D
  Ze <- S$ZY[, i] - S$ZX %*% coef[, i]
  XVX <- (S$XX - t(S$ZX) %*% M %*% S$ZX)/th0
  list(th0 = th0, M = M, MZe = M %*% Ze, MZX = M %*% S$ZX, XVXinv = solve(XVX))
})

##Tests, set by set
res <- lapply(seq_along(sets), function(j){
  Gs <- as.matrix(G[, sets[[j]], drop = FALSE])
  ZG <- as.matrix(crossprod(Z, Gs))
  GG <- crossprod(Gs)
  GX <- crossprod(Gs, X)
  Ge <- crossprod(Gs, E)
  out <- t(sapply(seq_len(m), function(i){
    a <- null[[i]]
    MZG <- a$M %*% ZG
    u <- (Ge[, i] - crossprod(ZG, a$MZe))/a$th0
    GVX <- (GX - crossprod(ZG, a$MZX))/a$th0
    W <- (GG - crossprod(ZG, MZG))/a$th0 - GVX %*% a$XVXinv %*% t(GVX)
    W <- (W + t(W))/2
    r <- qr(W)$rank
    if (r == ncol(W)) stat <- sum(u*solve(W, u))
    else stat <- sum(u*(ginv(W) %*% u))
    c(r, stat)
  }))
  data.frame(set = names(sets)[j], feature = feature, size = ncol(Gs),
             df = out[, 1], statistic = out[, 2])
})
res <- do.call(rbind, res)
res$p.value <- pchisq(res$statistic, res$df, lower.tail = FALSE)
rownames(res) <- NULL
res
}
