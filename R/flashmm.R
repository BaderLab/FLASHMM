#' Fit Linear Mixed-Effects Models Using Model Formulas
#'
#' @description
#' \code{flashmm} fits a linear mixed-effects model (LMM) to one or many responses using model formulas and a data frame of predictors.
#' It builds the design matrices, computes the summary-level data block by block, and passes them to \code{\link{lmm}}.
#' The fixed effects and variance components are estimated by restricted maximum likelihood (REML) or maximum likelihood (ML) using the Fisher scoring algorithm.
#' See \code{\link{lmm}} for the model.
#'
#' @param Y the responses: a numeric vector of one response, a features-by-samples matrix of responses, \eqn{[y_1, \ldots, y_m]^T},
#' or a character vector naming the columns of \code{data} that contain the responses. Missing values are not allowed.
#' For single-cell RNA sequencing (scRNA-seq) data, \code{Y} is a genes-by-cells expression matrix of raw counts, log-transformed values or normalized values.
#' @param fixed a one-sided formula for the fixed effects, e.g., \code{~ x + trt}, used to create the design matrix \eqn{X} by \code{\link[stats]{model.matrix}}.
#' @param random a one-sided formula for a single random-effects component, e.g., \code{~ 0 + subject},
#' or a list of one-sided formulas for several components, e.g., \code{list(~ 0 + subject, ~ 0 + x:subject)}.
#' Each formula creates one block \eqn{Z_i} of the random-effects design matrix by \code{\link[stats]{model.matrix}}.
#' @param data a data frame containing the variables in \code{fixed} and \code{random} (and the responses if \code{Y} is a character vector),
#' with rows corresponding to the samples, i.e., the columns of \code{Y}.
#' @param is.counts a logical scalar. If \code{TRUE}, \code{Y} contains raw counts, which are transformed to \eqn{\log_2(1 + Y)} before fitting.
#' Defaults to \code{FALSE}, i.e., \code{Y} is used as given.
#' @param nBlocks the number of blocks into which the rows of \code{Y} are divided when computing the summary-level data, to reduce memory usage.
#' If \code{NULL} (default), \code{nBlocks = ceiling((ncol(Y)*1e-08)*nrow(Y))}. If the error "vector memory limit reached" occurs, increase \code{nBlocks}.
#' @inheritParams lmm
#'
#' @inherit lmm return details references
#'
#' @seealso \code{\link{lmmfit}} for fitting from design matrices;
#' \code{\link{lmm}} for fitting from summary-level data;
#' \code{\link{lmmtest}}, \code{\link{lrtest}}, \code{\link{waldtest}} and \code{\link{scoretest}} for hypothesis testing.
#'
#' @importFrom MASS ginv
#' @importFrom stats pt model.matrix
#' @import Matrix
#'
#' @examples
#' #Generate data
#' set.seed(2024)
#'
#' #Y: gene expression matrix
#' n <- 1e3
#' m <- 10
#' Y <- matrix(rnorm(m*n), m, n)
#' rownames(Y) <- paste0("Gene", 1:nrow(Y))
#'
#' #data: samples (sam) and treatments (trt)
#' data <- data.frame(trt = character(n), sam = character(n))
#' data$trt <- sample(c("A", "B"), n, replace = TRUE)
#' q <- 10
#' data$sam <- paste0("S", sample.int(q, n, replace = TRUE))
#'
#' #Model formulas
#' fixed <- ~ 0 + trt
#' random <- ~ 0 + sam
#'
#' #Fit LMM by flashmm with model formulas
#' fit1 <- flashmm(Y, fixed, random, data = data, is.counts = FALSE)
#'
#' #Fit LMM by lmmfit with design matrices
#' X <- model.matrix(fixed, data)
#' Z <- model.matrix(random, data)
#' d <- ncol(Z)
#' fit2 <- lmmfit(Y, X, Z, d = d)
#' identical(fit1, fit2)
#'
#' #Fit LMM by lmm with summary-level data
#' SS <- computeSS(X, Y, Z)
#' fit3 <- lmm(d = d, summarydata = SS)
#' identical(fit2, fit3)
#'
#' #t-tests of the fixed effects and a contrast
#' lmmtest(fit1)
#' lmmtest(fit1, index = 2)
#' lmmtest(fit1, contrast = cbind("B-A" = c(-1, 1)))
#'
#' @export
flashmm <- function(Y, fixed, random, data, is.counts = FALSE, method = c("REML", "ML"), nBlocks = NULL, theta0 = NULL, max.iter = 50, epsilon = 1e-5, LBfactor = 0.1, output.cov = TRUE, output.FIM = FALSE, output.RE = FALSE, output.SS = FALSE, verbose = FALSE)
{
stopifnot(!any(is.na(Y)))
if (is.character(Y)){
	stopifnot(all(Y %in% colnames(data)))
	Y <- t(data[, Y, drop = FALSE])
}
if (is.vector(Y)) Y <- t(Y)
stopifnot(ncol(Y) == nrow(data))

method <- match.arg(method)

##fixed effects desigm matrix
if (!inherits(fixed, "formula") || length(fixed) != 2) {
	stop("fixed-effects model must be a formula of the form \" ~ covariates\"")
	}
stopifnot(all(all.vars(fixed) %in% colnames(data)))

X <- model.matrix(fixed, data = data)

##random effects desigm matrix
if (is.list(random)) {
	Z <- NULL
	dcp <- NULL
	for (i in 1:length(random)) {
		if (!inherits(random[[i]], "formula") || length(random[[i]]) != 2) {
			stop("random-effects model must be a formula of the form \" ~ random_variables\"")
		}
		stopifnot(all(all.vars(random[[i]]) %in% colnames(data)))
	Z <- cbind(Z, model.matrix(random[[i]], data = data))
	dcp <- c(dcp, ncol(Z))
	}
	dcp <- dcp - c(0, dcp[-length(dcp)])
} else {
	if (!inherits(random, "formula") || length(random) != 2) {
		stop("random-effects model must be a formula of the form \" ~ random_variables\"")
	}
	stopifnot(all(all.vars(random) %in% colnames(data)))
	Z <- model.matrix(random, data = data)
	dcp <- ncol(Z)
}

stopifnot(sum(dcp) == ncol(Z))

##summary statistics
if (is.null(nBlocks)) nBlocks <- ceiling((ncol(Y)*1e-08)*nrow(Y))

nr <- nrow(Y)
if (nBlocks > nr) nBlocks <- nr
blsize <- round(nr/nBlocks)
if (nBlocks*blsize < nr) blsize <- round(nr/nBlocks) + 1

XY <- NULL
ZY <- NULL
Ynorm <- NULL
for (i in 1:nBlocks){
  j <- (1+(i-1)*blsize):(min(nr, i*blsize))
  if (is.counts) {
  	Yj <- log2(1 + Y[j, , drop = FALSE])
  	XY <- cbind(XY, t(Yj%*%X))
  	ZY <- cbind(ZY, t(Yj%*%Z))
  	Ynorm <- c(Ynorm, rowSums(Yj*Yj))
  	rm(Yj)
  } else {
  	XY <- cbind(XY, t(Y[j, , drop = FALSE]%*%X))
  	ZY <- cbind(ZY, t(Y[j, , drop = FALSE]%*%Z))
  	Ynorm <- c(Ynorm, rowSums(Y[j, , drop = FALSE]*Y[j, , drop = FALSE]))
  }
}

n <- nrow(X)
XX <- t(X)%*%X
ZX <- t(Z)%*%X
ZZ <- t(Z)%*%Z

rm(X, Y, Z)
gc()

lmm(XX, XY, ZX, ZY, ZZ, Ynorm = Ynorm, n = n, d = dcp, theta0 = theta0, method = method, max.iter = max.iter, epsilon = epsilon, LBfactor = LBfactor, output.cov = output.cov, output.FIM = output.FIM, output.RE = output.RE, output.SS = output.SS, verbose = verbose)
}
