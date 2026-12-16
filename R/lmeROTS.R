# Function to run the lme model
`runlme` <- function(i, formula, data, metadata) {
  tryCatch({
    fit <- suppressMessages(suppressWarnings(lme4::lmer(formula, data=cbind(metadata,exprs=c(t(data[i,]))))))
    coef <- coefficients(summary(fit))
    co <- coef[-1,1]; names(co) <- paste("coef",rownames(coef)[-1],sep=".")
    se <- coef[-1,2]; names(se) <- paste("se",rownames(coef)[-1],sep=".")
    return(c(co,se))
  }, error = function(e) {
    return(NA)
  })
}

# lmeROTS
`lmeROTS` <- function(formula, data, metadata, B=100, K=NULL, seed=NULL, a1=NULL, a2=NULL, terms=NULL, B.strata=NULL, BPPARAM=bpparam()) {
  if (is(data, "ExpressionSet"))
    data <- Biobase::exprs(data)
  
  # Check variables in formula
  formula <- as.formula(formula)
  if(!("exprs" %in% all.vars(formula))) {
    stop("Term 'exprs' missing from the formula.")
  }
     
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
  lme.original <- bplapply(1:nrow(data), function(i) runlme(i, formula, data, metadata), BPPARAM=BPPARAM)
  names <- names(lme.original[[which.max(sapply(lme.original, length))]])
  for (i in 1:length(lme.original)) {
    lme.original[[i]] <- lme.original[[i]][names]
  }
  lme.original <- do.call("rbind", lme.original)
  colnames(lme.original) <- names
  rownames(lme.original) <- rownames(data)

  # Run over bootstraps
  message("Running bootstraps")
  lme.boot <- bplapply(1:ncol(boot), function(x) {
    out <- lapply(1:nrow(data), function(i) runlme(i, formula, data[,boot[,x]], metadata[boot[,x],,drop=FALSE]))
    out[is.na(out)] <- list(rep(NA,ncol(lme.original)))
    out <- do.call("rbind",out)
    out <- out[,match(colnames(lme.original),colnames(out))]
    colnames(out) <- colnames(lme.original)
    return(out)
  }, BPPARAM=BPPARAM)
  
  # Run over permutations
  message("Running permutations")
  lme.null <- bplapply(1:ncol(perm), function(x) {
    out <- lapply(1:nrow(data), function(i) runlme(i, formula, data, metadata[perm[,x],,drop=FALSE]))
    out[is.na(out)] <- list(rep(NA,ncol(lme.original)))
    out <- do.call("rbind",out)
    out <- out[,match(colnames(lme.original),colnames(out))]
    colnames(out) <- colnames(lme.original)
    return(out)
  }, BPPARAM=BPPARAM)
  
  # Optimize parameters
  ROTS.output <- optimizeModel(data=data, model.original=lme.original, model.boot=lme.boot, model.null=lme.null, B=B, K=K, seed=seed, a1=a1, a2=a2, terms=terms, BPPARAM=BPPARAM)
  class(ROTS.output) <- "regROTS"
  return(ROTS.output)
}
