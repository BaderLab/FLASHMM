#' Simulate Multi-Sample, Multi-Cell-Type scRNA-seq Data
#'
#' @description
#' \code{simuRNAseq} simulates single-cell RNA sequencing (scRNA-seq) counts for multiple subjects (samples), multiple clusters (cell types) and two conditions (treatment and control)
#' from a negative binomial (NB) distribution, using reference counts as the background (control).
#'
#' @details
#' \strong{Genes.} The simulated genes are randomly selected from the reference data.
#' If the number of simulated genes equals the number of reference genes, the reference gene names are kept.
#' The NB dispersions are estimated from the reference counts by the method of moments, and the NB means of the control by the sample means.
#' For differentially expressed (DE) genes, the mean in the treated condition is shifted by a log-fold change (logFC) drawn uniformly between \code{minbeta} and \code{maxbeta}.
#' Each DE gene is specific to one cell type.
#'
#' \strong{Cells.} The simulated cells are randomly selected from the metadata, which assigns each cell to a subject, a cell type and a condition.
#' The metadata can be taken from the reference data or, if not given, are generated randomly.
#' Random effects of the subjects, drawn independently for each gene and subject with variance \code{var.randomeffects}, are added to the log NB means.
#'
#' Set a random seed with \code{\link{set.seed}} before calling \code{simuRNAseq} to make the simulation reproducible.
#'
#' @param counts a genes-by-cells matrix of reference counts. If missing, reference counts are generated from an NB distribution.
#' @param nGenes the number of genes to simulate. Defaults to \code{nrow(counts)}.
#' @param nCells the number of cells to simulate. Defaults to \code{ncol(counts)}.
#' @param metadata a data frame of cell metadata with rows corresponding to the columns of \code{counts} and columns
#' \code{sam} (subject labels), \code{cls} (cell-type labels) and \code{trt} (conditions). If \code{NULL} (default), it is generated randomly.
#' @param samples.nested a logical scalar. If \code{TRUE} (default) and \code{metadata} is not given, each subject belongs to one condition only, i.e., subjects are nested in conditions.
#' @param nsam the number of subjects. Defaults to 25.
#' @param ncls the number of clusters (cell types). Defaults to 10.
#' @param ntrt the number of conditions. Defaults to 2; only one condition is treated.
#' @param trt the label of the treated condition. If \code{NULL} (default), the last condition in sorted order is treated.
#' @param nDEgenes the total number of DE genes. Defaults to \code{ncls}.
#' @param nDEgenesType a vector, named by cell-type labels, of the numbers of DE genes specific to each cell type.
#' If missing, \code{nDEgenes} is split randomly among cell types according to \code{pDEgenesType}.
#' @param pDEgenesType a vector of the proportions of DE genes in each cell type. If \code{NULL} (default), the proportions are equal.
#' @param adjust.library.size a logical scalar. If \code{TRUE} (default), cell-specific library sizes of the reference counts are used; otherwise, all cells have the mean library size.
#' @param direction a character string specifying whether DE genes are up-regulated (\code{"up"}), down-regulated (\code{"down"}), or either (\code{"both"}, default).
#' @param minbeta the lower bound of the absolute logFC of DE genes. Defaults to 0.25.
#' @param maxbeta the upper bound of the absolute logFC of DE genes, with \code{minbeta < maxbeta}. Defaults to 1.
#' If \code{direction = "both"}, \code{minbeta*maxbeta > 0}; if \code{"up"}, \code{minbeta > 0}; if \code{"down"}, \code{maxbeta < 0}.
#' @param var.randomeffects the variance of the subject random effects. Defaults to 0.1.
#'
#' @return A list with the following components:
#'    \item{ref.mean.dispersion}{a data frame of the NB means and dispersions of the reference genes.}
#'    \item{metadata}{a data frame of the cell metadata with columns \code{sam} (subjects), \code{cls} (cell types), \code{trt} (conditions) and \code{libsize} (library sizes).}
#'    \item{counts}{a genes-by-cells matrix of the simulated counts.}
#'    \item{DEgenes}{a data frame of the DE genes with columns \code{gene}, \code{beta} (logFC) and \code{cluster} (the cell type in which the gene is DE).}
#'    \item{treatment}{the label of the treated condition.}
#'
#' @seealso \code{\link{flashmm}} for analyzing the simulated data.
#'
#' @importFrom stats rbinom rmultinom rnbinom rnorm rpois runif
#' @import Matrix
#'
#' @examples
#' #Simulate a multi-sample multi-cell-type scRNA-seq dataset.
#' set.seed(2412)
#' refdata <- simuRNAseq(nGenes = 50, nCells = 1000, nsam = 25, ncls = 4, ntrt = 2, nDEgenes = 6)
#' str(refdata)
#' #The samples are nested in a condition.
#' table(refdata$metadata[, c("sam", "trt")])
#'
#' #Simulate a multi-sample multi-cell-type scRNA-seq dataset with reference data.
#' dat <- simuRNAseq(refdata$counts)
#' str(dat)
#'
#' all(rownames(dat$counts) == rownames(refdata$counts))
#' all(colnames(dat$counts) == colnames(refdata$counts))
#'
#' #Analyze differentially expressed (DE) genes specific to a cell-type using LMM.
#' Y <- log(dat$counts + 1) #expressions (log-transformed counts)
#' X <- model.matrix(~ 0 + log(libsize) + cls + cls:trt, data = dat$metadata)
#' Z <- model.matrix(~ 0 + sam, data = dat$metadata)
#' d <- ncol(Z)
#'
#' #Fit LMM using cell-level data.
#' fit <- lmmfit(Y, X, Z, d = d)
#'
#' #Fit LMM using summary-level data.
#' #Compute and store the summary-level data:
#' n <- nrow(X)
#' XX <- t(X)%*%X
#' XY <- t(Y%*%X)
#' ZX <- t(Z)%*%X
#' ZY <- t(Y%*%Z)
#' ZZ <- t(Z)%*%Z
#' Ynorm <- rowSums(Y*Y)
#' fitss <- lmm(XX, XY, ZX, ZY, ZZ, Ynorm = Ynorm, n = n, d = d)
#'
#' identical(fit, fitss)
#'
#' #Hypothesis testing
#' test <- lmmtest(fit)
#' head(test)
#'
#' #The DE genes specific to a cell-type.
#' tail(test[, grep(":", colnames(test))])
#'
#' @export
simuRNAseq <- function(counts, nGenes = nrow(counts), nCells = ncol(counts), metadata = NULL, samples.nested = TRUE, nsam = 25, ncls = 10, ntrt = 2, trt = NULL, nDEgenes = ncls, nDEgenesType, pDEgenesType = NULL, adjust.library.size = TRUE, direction = c("both", "up", "down"), minbeta = 0.25, maxbeta = 1, var.randomeffects = 0.1)
{
##Direction of DE genes	' effects
direction <- match.arg(direction)
stopifnot(minbeta < maxbeta)
if (direction == "both") {
	stopifnot(minbeta*maxbeta > 0)
} else {
	if (direction == "up") stopifnot(minbeta > 0)
	else stopifnot(maxbeta < 0)
}

##reference counts
if (missing(counts)){
	stopifnot(!missing(nGenes), !missing(nCells))
	mu <- 1 + rpois(nGenes, lambda = 1)
	size <- 1 + rpois(nGenes, lambda = 1)
	counts <- matrix(rnbinom(nGenes*nCells, size = size, mu = mu), nrow = nGenes, ncol = nCells)
	colnames(counts) <- paste0("Cell", 1:nCells)
	rownames(counts) <- paste0("Gene", 1:nGenes)
}

##reference meta data
##sam: subjects (samples)
##cls: clusters (cell-types)
##trt: treatments (conditions)
if (is.null(metadata)){
	ncs <- ncol(counts)
	metadata <- data.frame(
	sam = paste0("S", sample.int(nsam, ncs, replace = TRUE)),
	cls = as.character(sample.int(ncls, ncs, replace = TRUE)),
	trt = LETTERS[sample.int(ntrt, ncs, replace = TRUE)])
	if (samples.nested) {
		nsamtrt <- c(rmultinom(1, nsam, prob = rep(1/ntrt, ntrt)))
		trtset <- unique(metadata$trt)
		for (k in 1:length(trtset)){
			index <- (metadata$trt == trtset[k])
			metadata$sam[index] <- paste0(trtset[k], sample.int(nsamtrt[k], sum(index), replace = TRUE))
		}
	}
	rownames(metadata) <- colnames(counts)
} else {
	stopifnot(all(c("sam", "cls", "trt") %in% colnames(metadata)), all(colnames(counts) == rownames(metadata)))
	if (!is.null(trt)) stopifnot(trt %in% metadata$trt)
	}

##library size
metadata$libsize <- colSums(counts)
if (!adjust.library.size){
	metadata$libsize <- mean(metadata$libsize)
}

##mean and dispersion for the genes in the reference data
##MME dispersions
mu <- rowMeans(counts)
n <- ncol(counts)
v <- rowSums(counts^2)/(n-1) - n*mu^2/(n-1)
size <- mu^2/(v - mu)
meandisp <- data.frame(mu = mu, dispersion = size)
rownames(meandisp) <- rownames(counts)

##The genes to be simulated
##sampling genes
musize <- meandisp

if (any(v <= mu) | any(mu <= 0)){
	index <- ((v > mu) & (mu > 0))
	if (any(mu <= 0)) message(paste0("Message: removing ", sum(mu <= 0), " row(s) with zero mean."))
	if (any(v <= mu)) message(paste0("Message: removing ", sum(v <= mu), " row(s) with var < or = mu."))
	musize <- meandisp[index, ]
	counts <- counts[index, ]
	}

if (nrow(musize) != nGenes){
	musize <- musize[sample.int(nrow(musize), nGenes, replace = (nrow(musize) < nGenes)), ]
	}
	mu <- musize$mu
	size <- musize$dispersion

##The cells to be simulated
##sampling cells
if (nrow(metadata) != nCells){
	metadata <- metadata[sample.int(nrow(metadata), nCells, replace = (nrow(metadata) < nCells)), ]
	}
	ntrt <- length(unique(metadata$trt))

##Number of DE genes in each cell-type (cluster)
clusters <- sort(unique(metadata$cls))
if (missing(nDEgenesType)){
	ncls <- length(clusters)
	if (is.null(pDEgenesType)) pDEgenesType <- rep(1/ncls, ncls)
	stopifnot(length(pDEgenesType) == ncls)
	nDEgenesType <- c(rmultinom(1, nDEgenes, prob = pDEgenesType))
	names(nDEgenesType) <- clusters
} else {
	stopifnot(length(nDEgenesType) == length(clusters))
	if (is.null(names(nDEgenesType))){
	message("Messages: 'nDEgenesType' is named by cell-types (clusters)")
	names(nDEgenesType) <- clusters
	}
}
nDEgenesType <- nDEgenesType[nDEgenesType > 0]
clusters <- NULL

##nDEgenes: numbers of DE genes
##Ng0: number of non-DE genes
##Ng: total genes
if (sum(nDEgenesType) != nDEgenes){
	nDEgenes <- sum(nDEgenesType)
	message(paste0("Message: number of DE genes is changed as ", nDEgenes, "."))
	}
Ng <- nrow(musize)
stopifnot(Ng >= nDEgenes)
Ng0 <- Ng - nDEgenes

##Counts
counts <- matrix(NA, nrow = Ng, ncol = nCells)
rownames(counts) <- rownames(musize)
colnames(counts) <- rownames(metadata)

##(1) Constant effects (non-DE or no change): diff(betas) = 0 or
##    betas = log(mu) = log(mu0) + centered-library-size
##(2) Add random samples effects: log(mu_s) = Xs*beta + Zs*Bs = log(mu) + Zs*Bs
##(3) Treatment (fixed) effects in one subpopulation (one cluster) with trt, e.g., "trt = B".

NgList <- c("0" = Ng0, nDEgenesType)

##DE genes
DEgenes <- data.frame(gene = rownames(musize)[(Ng0+1):Ng],
		beta = runif(nDEgenes, minbeta, maxbeta),
		cluster = NA)
if (direction == "both") DEgenes$beta <- (2*rbinom(nDEgenes, 1, prob = 0.5)-1)*DEgenes$beta


rownames(DEgenes) <- (Ng0+1):Ng
for (i in 1:length(nDEgenesType)){
	j <- (1+sum(NgList[1:i])):sum(NgList[1:(1+i)]) - Ng0
	DEgenes$cluster[j] <- names(nDEgenesType)[i]
	}

##center log-library-size
libsize <- log(metadata$libsize)
libsize <- libsize - mean(libsize)
##control and treatment (two conditions, i.e., ntrt = 2)
##trt: the treatment considered as the last condition if not specified.
if (is.null(trt)) {
	trt <- as.character(sort(unique(metadata$trt)))
	trt <- trt[length(trt)]
	}

##two conditions (control and treatment)
if (ntrt == 1) message("Message: only one condition, no treatment effects.")
if (ntrt > 2) message("Message: more than 2 conditions. Only one condition is considered as treatment.")
message(paste0("Message: the condition ", trt, " is treated."))

##counts generated by sampling
for (sam in unique(metadata$sam)){
	index <- (metadata$sam == sam)
	Ns <- sum(index)
	##contant effect + random effect (the effect of samples 'sam'),
	##which is a constant for a gene and all samples (subjects) == sam.
	##So variance within samples == sam is var.randomeffects.
	##But between sam1 and sam2, the correlation = 0.
	lfc <- log(mu) + rnorm(length(mu), sd = sqrt(var.randomeffects))
	lfcsam <- lfc + matrix(libsize[index], nrow = Ng, ncol = Ns, byrow = TRUE)
	counts[, index] <- matrix(rnbinom(Ng*Ns, size = size, mu = exp(lfcsam)), nrow = Ng, ncol = Ns)

	##treatment effects
	for (i in 1:length(nDEgenesType)){
		indexB <- index & (metadata$trt == trt) & (metadata$cls == names(nDEgenesType)[i])
		Nsi <- sum(indexB)
		if (Nsi > 0){
		Ngi <- nDEgenesType[i]
		j <- (1+sum(NgList[1:i])):sum(NgList[1:(1+i)])
		lfci <- lfc[j] + DEgenes$beta[j - Ng0]
		lfci <- lfci + matrix(libsize[indexB], nrow = Ngi, ncol = Nsi, byrow = TRUE)
		counts[j, indexB] <- matrix(rnbinom(Ngi*Nsi, size = size[j], mu = exp(lfci)), nrow = Ngi, ncol = Nsi)
		}
	}
	}

list(ref.mean.dispersion = meandisp, metadata = metadata, counts = counts, DEgenes = DEgenes, treatment = trt)
}
