# customROTS
`customROTS` <- function(func, data, metadata, B=100, K=NULL, seed=NULL, a1=NULL, a2=NULL, B.strata=NULL, BPPARAM=bpparam()) {
  if (is(data, "ExpressionSet"))
    data <- Biobase::exprs(data)
     
  # Set bootstraps and permutations
  if(!is.null(seed)) {
    set.seed(seed, kind="default")
  }
  if(!is.null(B.strata)) {
    boot <- t(bootstrapSamples(data, 2*B, labels=B.strata, paired=FALSE))
    perm <- t(permutatedSamples(data, 2*B, cl=B.strata))
  } else {
    boot <- t(bootstrapSamples(data, 2*B, labels=rep(1,nrow(metadata)), paired=FALSE))
    perm <- t(permutatedSamples(data, 2*B, cl=rep(1,nrow(metadata))))
  }
  
  # Original
  message("Running initial model")
  
  custom.original <- func(data, metadata)
  colnames(custom.original) <- c("coef.custom","se.custom")
  rownames(custom.original) <- rownames(data)

  # Run over bootstraps
  message("Running bootstraps")
  custom.boot <- bplapply(1:ncol(boot), function(x) {
    out <- func(data[,boot[,x]], metadata[boot[,x],,drop=FALSE])
    return(out)
  }, BPPARAM=BPPARAM)
  
  # Run over permutations
  message("Running permutations")
  custom.null <- bplapply(1:ncol(perm), function(x) {
    out <- func(data, metadata[perm[,x],,drop=FALSE])
    return(out)
  }, BPPARAM=BPPARAM)
  
  # Optimize parameters
  ROTS.output <- optimizeModel(data=data, model.original=custom.original, model.boot=custom.boot, model.null=custom.null, B=B, K=K, seed=seed, a1=a1, a2=a2, terms=NULL, BPPARAM=BPPARAM)
  class(ROTS.output) <- "regROTS"
  return(ROTS.output)
}


