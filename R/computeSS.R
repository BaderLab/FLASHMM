#' Compute Summary-Level Data from Individual-Level Data
#'
#' @description
#' \code{computeSS} computes the summary-level data (summary statistics) used by \code{\link{lmm}} and \code{\link{scoretest}}:
#' \itemize{
#' \item \code{XX = t(X)\%*\%X}
#' \item \code{XY = t(X)\%*\%t(Y)}
#' \item \code{ZX = t(Z)\%*\%X}
#' \item \code{ZY = t(Z)\%*\%t(Y)}
#' \item \code{ZZ = t(Z)\%*\%Z}
#' \item \code{Ynorm = rowSums(Y*Y)}
#' \item \code{n = nrow(X)}
#' }
#' The summary-level data have dimensions that do not depend on the number of samples, so they can be stored, shared and reused
#' (e.g., when individual-level data cannot be shared) to fit LMMs without the individual-level data.
#'
#' @param X a design matrix for the fixed effects, with rows corresponding to the columns of \code{Y}.
#' @param Y a numeric vector of one response, or a features-by-samples matrix of responses (e.g., a genes-by-cells expression matrix).
#' @param Z a design matrix for the random effects, with rows corresponding to the columns of \code{Y}.
#' @param nBlocks the number of blocks into which the rows of \code{Y} are divided, to reduce memory usage.
#' If \code{NULL} (default), \code{nBlocks = ceiling((ncol(Y)*1e-08)*nrow(Y))}. If the error "vector memory limit reached" occurs, increase \code{nBlocks}.
#' The result does not depend on \code{nBlocks}.
#'
#' @return A list with components: \code{n}, \code{XX}, \code{XY}, \code{ZX}, \code{ZY}, \code{ZZ} and \code{Ynorm}, as defined above.
#'
#' @seealso \code{\link{lmm}}, \code{\link{scoretest}}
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
#' #The result does not depend on nBlocks.
#' s1 <- computeSS(X, Y, Z, nBlocks = 1)
#' s2 <- computeSS(X, Y, Z, nBlocks = 2)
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
