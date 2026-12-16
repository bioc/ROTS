\name{customROTS}
\alias{customROTS}
\title{Reproducibility-Optimized Test Statistic (ROTS)}

\description{
	Calculates the reproducibility-optimized test statistic (ROTS) for
	ranking features (e.g. genes) in order of evidence for differential expression
	using customized user-provided functionality
}

\usage{
	customROTS(func, data, metadata, B = 100, K = NULL, seed = NULL,
	a1 = NULL, a2 = NULL, B.strata = NULL, BPPARAM = bpparam())
}

\arguments{
  \item{func}{User-provided custom function that is used for reproducibility
  optimization. The function should take \code{data} and \code{metadata} as
  parameters, calculate the desired statistic for each row of the data, and
  return a matrix with the effect sizes in the first column and standard errors
  in the second column. See examples for details.}
	\item{data}{A numeric data matrix in which rows correspond
		to features and columns correspond to samples.}
	\item{metadata}{A data matrix in which rows correspond
		to samples and columns correspond to explanatory variables.}
	\item{B}{An integer specifying the number of bootstrap and permutation
		resamplings (default 100).}
	\item{K}{An integer indicating the largest top list size considered.
	  If no value is given, 1/4 of the features are used.}
	\item{seed}{An integer seed for the random number generator.}
	\item{a1, a2}{Non-negative parameters. See Details of function \code{ROTS} for further information.}
	\item{B.strata}{Stratification for sampling.}
	\item{BPPARAM}{BiocParallel back-end if other than default.}
	
}

\details{The reproducibility-optimization procedure ROTS enables the
	selection of a suitable feature ranking statistic directly from the given
	dataset. This function allows the use of custom models as a basis
	for reproducibility-optimization procedure.
}

\value{
  \code{customROTS} returns an object of class \code{regROTS}, containing the
  following components:
	
	\item{d}{the value of the optimized ROTS-statistic for each feature.}
  \item{coef}{coefficients of the model for each feature.}
	\item{pvalue}{the corresponding pvalues.}
	\item{FDR}{the corresponding FDR-values.}
	\item{a1}{the optimized parameter a1.}
	\item{a2}{the optimized parameter a2.}
	\item{k}{the optimized top list size.}
	\item{R}{the optimized reproducibility value.}
	\item{Z}{the optimized reproducibility Z-score.}
	\item{ztable}{the full reproducibility table.}
}

\author{
	Tomi Suomi, Laura L. Elo\cr
	Maintainer: Tomi Suomi <tomi.suomi@utu.fi>
}

\examples{
## Analysis of variance using base aov function
\dontrun{
func.aov <- function(data, metadata) {
  stat <- sapply(1:nrow(data), function(x) {
    summary.lm(aov(data[x,] ~ metadata$group))$coefficients[2,c(1,2)]
  })
  cbind(stat["Estimate",], stat["Std. Error",])
}
rots.out <- customROTS(func.aov, data, data.meta)}

## Empirical Bayes approach with limma
\dontrun{
library(limma)
func.limma <- function(data, metadata) {
  design <- model.matrix(~ metadata$group)
  fit <- eBayes(lmFit(data, design))
  coef <- fit$coefficients[,2]
  se <- sqrt(fit$s2.post) * fit$stdev.unscaled[,2]
  cbind(coef, se)
}
rots.out <- customROTS(func.limma, data, data.meta)}
}

\keyword{math}
