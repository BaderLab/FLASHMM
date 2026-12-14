#' Fit Linear Mixed-Effects Models from Design Matrices
#'
#' @description
#' \code{lmmfit} fits a linear mixed-effects model (LMM) to one or many responses from the response matrix and the fixed- and random-effects design matrices.
#' It computes the summary-level data block by block and passes them to \code{\link{lmm}}.
#' The fixed effects and variance components are estimated by restricted maximum likelihood (REML) or maximum likelihood (ML) using the Fisher scoring algorithm.
#' See \code{\link{lmm}} for the model.
#'
#' @param Y a numeric vector of one response, or a features-by-samples matrix of responses, \eqn{[y_1, \ldots, y_m]^T}.
#' For single-cell RNA sequencing (scRNA-seq) data, \code{Y} is a genes-by-cells matrix of log-transformed or normalized expression values.
#' @param X a design matrix for the fixed effects, with rows corresponding to the columns of \code{Y}.
#' @param Z a design matrix, \eqn{[Z_1, \ldots, Z_k]}, for the \eqn{k} random-effects components, with rows corresponding to the columns of \code{Y}.
#' @param d a vector \eqn{(d_1, \ldots, d_k)}, where \eqn{d_i} is the number of columns of \eqn{Z_i}, so that \code{sum(d) == ncol(Z)}.
#' Defaults to \code{ncol(Z)}, i.e., a single random-effects component.
#' @param nBlocks the number of blocks into which the rows of \code{Y} are divided when computing the summary-level data, to reduce memory usage.
#' Defaults to \code{ceiling((ncol(Y)*1e-08)*nrow(Y))}. If the error "vector memory limit reached" occurs, increase \code{nBlocks}.
#' @inheritParams lmm
#'
#' @inherit lmm return details references
#'
#' @seealso \code{\link{flashmm}} for fitting with model formulas;
#' \code{\link{lmm}} for fitting from summary-level data;
#' \code{\link{lmmtest}}, \code{\link{lrtest}}, \code{\link{waldtest}} and \code{\link{scoretest}} for hypothesis testing.
#'
#' @importFrom MASS ginv
#' @importFrom stats pt
#' @import Matrix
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
#' #Fit LMM from the individual-level data
#' fit <- lmmfit(Y, X, Z, d = d)
#' str(fit)
#'
#' #Fit LMM from the summary-level data
#' SS <- computeSS(X, Y, Z)
#' fitss <- lmm(d = d, summarydata = SS)
#' identical(fit, fitss)
#'
#' #t-tests of the fixed effects and a contrast
#' lmmtest(fit)
#' lmmtest(fit, index = 2)
#' lmmtest(fit, contrast = cbind("B-A" = c(-1, 1)))
#'
#' @export
lmmfit <- function(Y, X, Z, d = ncol(Z), method = c("REML", "ML"), nBlocks = ceiling((ncol(Y)*1e-08)*nrow(Y)), theta0 = NULL, max.iter = 50, epsilon = 1e-5, LBfactor = 0.1, output.cov = TRUE, output.FIM = FALSE, output.RE = FALSE, output.SS = FALSE, verbose = FALSE)
{
stopifnot(!any(is.na(Y)), !any(is.na(X)), !any(is.na(Z)))
if (is.vector(Y)) {
	Y <- t(Y)
	nBlocks <- 1
	}
stopifnot(ncol(Y) == nrow(X), ncol(Y) == nrow(Z))

method <- match.arg(method)

nr <- nrow(Y)
if (nBlocks > nr){
	message(paste0("Note: nBlocks=", nBlocks, " by default, changed to nrow(Y), i.e., nBlocks=", nr, "."))
	nBlocks <- nr
}
size <- round(nr/nBlocks)
if (nBlocks*size < nr) size <- round(nr/nBlocks) + 1

XY <- NULL
ZY <- NULL
Ynorm <- NULL
for (i in 1:nBlocks){
  j <- (1+(i-1)*size):(min(nr, i*size))
  XY <- cbind(XY, t(Y[j, , drop = FALSE]%*%X))
  ZY <- cbind(ZY, t(Y[j, , drop = FALSE]%*%Z))
  Ynorm <- c(Ynorm, rowSums(Y[j, , drop = FALSE]*Y[j, , drop = FALSE]))
}

n <- nrow(X)
XX <- t(X)%*%X
ZX <- t(Z)%*%X
ZZ <- t(Z)%*%Z

lmm(XX, XY, ZX, ZY, ZZ, Ynorm = Ynorm, n = n, d = d, theta0 = theta0, method = method, max.iter = max.iter, epsilon = epsilon, LBfactor = LBfactor, output.cov = output.cov, output.FIM = output.FIM, output.RE = output.RE, output.SS = output.SS, verbose = verbose)
}
