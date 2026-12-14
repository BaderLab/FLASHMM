#' t-Tests of Fixed Effects and Their Contrasts
#'
#' @description
#' \code{lmmtest} tests the fixed effects, or linear contrasts of the fixed effects, of a fitted linear mixed-effects model by t-statistics,
#' separately for each feature (response).
#'
#' @param fit a model fitted by \code{\link{flashmm}}, \code{\link{lmmfit}} or \code{\link{lmm}} with \code{output.cov = TRUE} (the default).
#' The components \code{coef}, \code{cov} and \code{df} are used.
#' @param index a vector of integers or character strings (row names of \code{fit$coef}) indicating which fixed effects are tested.
#' Defaults to all fixed effects. Ignored if \code{contrast} is given.
#' @param contrast a matrix with \code{nrow(fit$coef)} rows whose columns are the contrasts of the fixed effects to be tested, e.g., created by \code{\link{contrast.matrix}}.
#' The column names are used to label the results.
#' @param alternative a character string specifying the alternative hypothesis, one of \code{"two.sided"} (default), \code{"less"} or \code{"greater"}.
#'
#' @return A matrix with one row per feature. For each tested effect or contrast, it has three columns: the estimate (suffix \code{_coef}),
#' the t-statistic (suffix \code{_t}) and the p-value (suffix \code{_p}). The t-statistics have \code{fit$df} degrees of freedom.
#'
#' @seealso \code{\link{contrast.matrix}}; \code{\link{lrtest}}, \code{\link{waldtest}} and \code{\link{scoretest}} for joint tests of several fixed effects and/or variance components.
#'
#' @importFrom stats pt
#'
#' @examples
#' set.seed(2024)
#' n <- 1e3
#' Y <- matrix(rnorm(5*n), 5, n)
#' rownames(Y) <- paste0("Gene", 1:nrow(Y))
#' data <- data.frame(trt = sample(c("A", "B", "C"), n, replace = TRUE),
#'                    sam = paste0("S", sample.int(10, n, replace = TRUE)))
#' fit <- flashmm(Y, ~ 0 + trt, ~ 0 + sam, data = data)
#'
#' #Test all fixed effects
#' lmmtest(fit)
#'
#' #Test contrasts between treatments
#' contrast <- contrast.matrix(c(BvsA = "trtB - trtA", CvsA = "trtC - trtA"), rownames(fit$coef))
#' lmmtest(fit, contrast = contrast)
#'
#' @export
lmmtest <- function(fit, index, contrast = NULL, alternative = c("two.sided", "less", "greater")){
alternative <- match.arg(alternative)
	if (is.null(contrast)){
		if (missing(index)) index <- 1:nrow(fit$coef)
		contrast <- diag(nrow(fit$coef))
		colnames(contrast) <- rownames(fit$coef)
		contrast <- contrast[, index, drop = FALSE]
	}

	eff <- t(contrast)%*%fit$coef
	tval <- matrix(nrow = nrow(eff), ncol = ncol(eff), dimnames = dimnames(eff))
	for (j in 1:ncol(fit$coef)){
		tval[, j] <- eff[, j]/sqrt(diag(t(contrast)%*%fit$cov[,,j]%*%contrast))
		}

	df <- fit$df
	if (alternative == "less") {
        pval <- pt(tval, df)
    } else if (alternative == "greater") {
        pval <- pt(tval, df, lower.tail = FALSE)
    } else pval <- 2 * pt(-abs(tval), df)

	rownames(eff) <- paste0(rownames(eff), "_coef")
	rownames(tval) <- paste0(rownames(tval), "_t")
	rownames(pval) <- paste0(rownames(pval), "_p")

cbind(t(eff), t(tval), t(pval))
}
