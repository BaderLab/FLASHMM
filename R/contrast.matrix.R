#' Construct a Contrast Matrix
#'
#' @description
#' \code{contrast.matrix} constructs a contrast matrix from character expressions in the column names of a model (design) matrix,
#' e.g., to compare treatments. The result can be passed to \code{\link{lmmtest}} or, as \code{contrast.beta}, to \code{\link{waldtest}}.
#'
#' @param contrast a (named) character vector of expressions defining the contrasts in terms of \code{model.matrix.names},
#' e.g., \code{c(AvsB = "A-B", AvsBCD = "A-(B+C+D)/3")}. The names, if given, become the column names of the result.
#' @param model.matrix.names the column names of the model (design) matrix, e.g., \code{rownames(fit$coef)}. They must be unique.
#'
#' @return A numeric matrix with one row per element of \code{model.matrix.names} and one column per contrast.
#'
#' @seealso \code{\link{lmmtest}}, \code{\link{waldtest}}
#'
#' @examples
#' model_variables <- c("A", "B", "C", "D")
#' contrast <- c("AvsB" = "A-B", "AvsC" = "A-C", "AvsB.C.D" = "A-(B+C+D)/3")
#' contrast.matrix(contrast, model_variables)
#'
#' @export
contrast.matrix <- function(contrast, model.matrix.names){
	stopifnot(!any(duplicated(model.matrix.names)))

	cm <- matrix(nrow = length(model.matrix.names), ncol = length(contrast))
	rownames(cm) <- model.matrix.names
	colnames(cm) <- contrast
	nmct <- names(contrast)
	if (!is.null(nmct)){
		k <- (nmct != "") & (!is.na(nmct))
		colnames(cm)[k] <- nmct[k]
	}

	covars <- model.matrix.names
	#Special variables with bracket characters
	index <- union(grep("\\(", covars), grep("\\)", covars))
	if (length(index) > 0){
		for (i in index){
			xi <- paste0("SVar", i)
			vi <- gsub("\\)", "\\\\)", gsub("\\(", "\\\\(", covars[i]))
			contrast <- gsub(vi, xi, contrast)
			covars[i] <- xi
		}
	}

	#With colon punctuation mark
	covars <- gsub(":", "cl", covars)
	contrast <- gsub(":", "cl", contrast)

	mdcovars <- diag(length(covars))
	colnames(mdcovars) <- covars
	mdcovars <- as.data.frame(mdcovars)
	for (i in 1:length(contrast)){
		cm[, i] <- with(data = mdcovars, eval(parse(text = contrast[i])))
	}

return(cm)
}
