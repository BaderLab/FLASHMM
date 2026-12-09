#' Computing Summary-level Data from Individual-level Data
#'
#' @description computeSS can be used to compute the summary statistics (summary-level data) for \code{\link{lmm}} function, defined as
#' \itemize{
#' \item XX = t(X)\%*\%X
#' \item XY = t(X)\%*\%t(Y)
#' \item ZX = t(Z)\%*\%X
#' \item ZY = t(Z)\%*\%t(Y)
#' \item ZZ = t(Z)\%*\%Z
#' \item Ynorm = rowSums(Y*Y)
#' \item n = nrow(X)
#' }
#'
#' @param X a design matrix for fixed effects, with rows corresponding to the columns of Y.
#' @param Y a vector or features-by-samples matrix of responses (genes-by-cells matrix of gene expressions for scRNA-seq).
#' @param Z a design matrix for random effects, with rows corresponding to the columns of Y.
#' @param nBlocks the number of blocks into which large datasets are subdivided to reduce memory usage when computing summary statistics. The default value, nBlocks = ceiling((ncol(Y)*1e-08)*nrow(Y)), may not be adequate. If encountering the error: vector memory limit reached, you should increase the nBlocks value to avoid the issue.
#'
#' @return A list of summary statistics:
#' XX, XY, ZX, ZY, ZZ, Ynorm, and n.
#'
#' @examples
#' set.seed(2024)
#' n <- 1e3
#' p <- 2
#' X <- matrix(rnorm(p*n), n, p)
#' colnames(X) <- paste0("X", 1:ncol(X))
#' m <- 3
#' Y <- matrix(rnorm(m*n), m, n)
#' rownames(Y) <- paste0("Y", 1:nrow(Y))
#' q <- 4
#' Z <- gl(q, n/q, labels = letters[1:q])
#' Z <- model.matrix(~ 0 + Z)
#' computeSS(X, Y, Z)
#'
#' s1 <- computeSS(X, Y, Z, nBlocks = 1)
#' s2 <- computeSS(X, Y, Z, nBlocks = 2)
#'
#' identical(s1, s2)
#'
#' @import Matrix
#'
#' @export
computeSS <- function(X, Y, Z, nBlocks = NULL) {
	if (is.vector(Y)) {
		Y <- t(Y)
		nBlocks <- 1
		}
	stopifnot(!any(is.na(Y)), !any(is.na(X)), !any(is.na(Z)))
	stopifnot(ncol(Y) == nrow(X), ncol(Y) == nrow(Z))

	if (is.null(nBlocks)) nBlocks <- ceiling((ncol(Y)*1e-08)*nrow(Y))
	nr <- nrow(Y)
	if (nBlocks > nr) nBlocks <- nr

	size <- round(nr/nBlocks)
	if (nBlocks*size < nr) size <- round(nr/nBlocks) + 1

XY <- NULL
ZY <- NULL
Ynorm <- NULL
for (i in 1:nBlocks){
  j <- (1+(i-1)*size):(min(nr, i*size))
  XY <- cbind(XY, t(Y[j, , drop = FALSE]%*%X))
  ZY <- cbind(ZY, t(Y[j, , drop = FALSE ]%*%Z))
  Ynorm <- c(Ynorm, rowSums(Y[j, , drop = FALSE]*Y[j, , drop = FALSE]))
}

list(n = nrow(X),
	XX = t(X)%*%X,
	XY = XY,
	ZX = t(Z)%*%X,
	ZY = ZY,
	ZZ = t(Z)%*%Z,
	Ynorm = Ynorm)
}
