# Function to run the optimization
`optimizeModel` <- function(data, model.original, model.boot, model.null, B, K, seed, a1, a2, terms, BPPARAM) {
  
  ##  The reproducibility values in a dense lattice
  ssq <- c((0:9)/1000, (1:20)/100, (11:50)/50, (6:25)/5)
  N <- c( (1:20) * 5, (11:50) * 10, (21:40) * 25, (11:1000) * 100)
  
  ## Check for top list size
  if (is.null(K)) {
    K <- floor(nrow(data)/4)
    message(paste("No top list size K given, using",K))
  }
  if (K>nrow(data)*0.9) {
    warning("Top list size K is more than 90% of the data. Be cautious with reproducibility estimates.")
  }
  
  ## The top list size cannot be larger than the total number of genes
  K <- min(K,nrow(data))
  N <- N[N < K]
  
  # Terms
  n <- (ncol(model.original)/2)
  names <- gsub("coef\\.","",colnames(model.original)[1:n])
  
  sel.terms <- 1:n
  if (!is.null(terms)) {
    if(any(names %in% terms)) {
      sel.terms <- which(names %in% terms)
    }
  }
  
  results <- lapply((1:n)[sel.terms], function(v) {
    message(paste("Optimizing parameters:",names[v]))
    
    if(is.null(a1) | is.null(a2)) {
      
      ## Test statistics in the bootstrap (permutate) datasets.
      ## For each bootstrap (permutated) dataset, determine the signal log-ratio
      ## (D) and the standard error (S).
      D <- sapply(model.boot, function(x) x[,v])
      S <- sapply(model.boot, function(x) x[,v+n])
      pD <- sapply(model.null, function(x) x[,v])
      pS <- sapply(model.null, function(x) x[,v+n])
      
      ## Reproducibility matrix (bootstrap data):
      ## the rows correspond to the a1-values given in ssq (+ 1 for signal
      ## log-ratio only: a1=1, a2=0), the columns correspond to the different top
      ## list sizes
      reprotable <- matrix(nrow=length(ssq) + 1, ncol=length(N))
      colnames(reprotable) <- N
      row.names(reprotable) <- c(ssq, "slr")
      
      ## Reproducibility matrix (permuted data):
      ## the rows correspond to the a1-values given in ssq (+ 1 for signal
      ## log-ratio only: a1=1, a2=0), the columns correspond to the different top
      ## list sizes
      reprotable.P <- matrix(nrow=length(ssq) + 1, ncol=length(N))
      colnames(reprotable.P) <- N
      row.names(reprotable.P) <- c(ssq, "slr")
      
      ## Standard deviation matrix for the reproducibility values (bootstrap
      ## data): the rows correspond to the a1-values given in ssq (+ 1 for signal
      ## log-ratio only: a1=1, a2=0), the columns correspond to the different
      ## top list sizes
      reprotable.sd <- matrix(nrow=length(ssq) + 1, ncol=length(N))
      colnames(reprotable.sd) <- N
      row.names(reprotable.sd) <- c(ssq, "slr")
      
      for(i in 1 : length(ssq)){
        ## The overlaps between bootstrap samples. Rows correspond to different
        ## bootrsrap samples and columns corrospond to different top list size.
        ## Repeat for each parameter combination a1 and a2.
        overlaps <- matrix(0, nrow=B, ncol=length(N))
        overlaps.P <- matrix(0, nrow=B, ncol=length(N))
        
        ## Call the custom c++-loop 1.
        cResults =  calculateOverlaps1 (D, S, pD, pS, nrow(D), as.integer(N), length(N),
                                        ssq[i], as.integer(B), overlaps, overlaps.P)
        
        ## Colmeans & rowMeans are a lot faster than apply
        #         reprotable[i, ] <- colMeans(overlaps)
        #         reprotable.P[i, ] <- colMeans(overlaps.P)
        
        reprotable[i, ] <- colMeans(cResults[["overlaps"]])
        reprotable.P[i, ] <- colMeans(cResults[["overlaps_P"]])
        
        ## Standard deviation for each column
        ## same as reprotable.sd[i, ] <- apply(overlaps, 2, sd)
        ## or just sd(overlaps), but a lot faster.
        #         reprotable.sd[i,] <- sqrt(rowSums((t(overlaps) - reprotable[i,])^2) /
        #                                     (nrow(overlaps) - 1))
        reprotable.sd[i,] <- sqrt(rowSums((t(cResults[["overlaps"]]) - reprotable[i,])^2) /
                                    (nrow(cResults[["overlaps"]]) - 1)) 
        
      }
      
      i <- length(ssq) + 1
      
      overlaps <- matrix(0, nrow=B, ncol=length(N))
      overlaps.P <- matrix(0, nrow=B, ncol=length(N))
      
      ## Call the custom c++-loop 2.
      cResults = calculateOverlaps2 (D, pD, nrow(D), as.integer(N), length(N),
                                     as.integer(B), overlaps, overlaps.P)
      
      ## Free up memory
      rm(D, S)
      gc()
      
      reprotable[i, ] <- colMeans(cResults[["overlaps"]])
      reprotable.P[i, ] <- colMeans(cResults[["overlaps_P"]])
      ## Standard deviation for each column
      reprotable.sd[i,] <- sqrt(rowSums((t(cResults[["overlaps"]]) - reprotable[i,])^2) /
                                  (nrow(cResults[["overlaps"]]) - 1))
      
      ## Free up memory
      rm(overlaps, overlaps.P , cResults)
      gc()
      
      ## -------------------------------------------------------------------------
      
      ## Calculate the Z-statistic and find the top list size and the
      ## (a1,a2)-combination giving the maximal Z-value
      ztable <- (reprotable - reprotable.P) / reprotable.sd
      ## Rownames of ztable are c(ssq, "slr") and colnames are N
      
      ## Free up memory
      rm(reprotable.P, reprotable.sd)
      gc()
      
      sel <- which(ztable == max(ztable[is.finite(ztable)]), arr.ind=TRUE)
      ## Sel is a matrix containing the location(s) of the largest value (row,
      ## col). If the location of the largest value is not unique then nrow(sel)
      ## > 2 (length(sel) > 2)
      
      if(length(sel)>2) sel <- sel[1,]
      
      if(sel[1] < nrow(reprotable)) {
        a1 <- as.numeric(row.names(reprotable)[sel[1]])
        a2 <- 1
      }
      if(sel[1] == nrow(reprotable)) {
        a1 <- 1
        a2 <- 0
      }
      k <- as.numeric(colnames(reprotable)[sel[2]])
      R <- reprotable[sel[1],sel[2]]
      Z <- ztable[sel[1],sel[2]]
      
      ## Free up memory
      rm(reprotable)
      gc()
      
      ## Calculate the reproducibility-optimized test statistic based on the
      ## reproducibility-maximizing a1, a2 and k values and the corresponding FDR
      d <- model.original[,v] / (a1 + a2 * model.original[,v+n])
      pD <- pD/(a1 + a2 * pS)
      
      ## Free up memory
      rm(pS)
      gc()
      
      p <- calculateP(d, pD)
      FDR <- calculateFDR(d, pD, FALSE)
      
      ## Free up memory
      rm(pD)
      gc()
      
      names(p) <- names(FDR) <- rownames(data)
      out <- list(d=d, coef=model.original[,v], pvalue=p, FDR=FDR, a1=a1, a2=a2, k=k, R=R, Z=Z, ztable=ztable)
      return(out)
      
    } else {
      
      D <- sapply(model.boot, function(x) x[,v])
      S <- sapply(model.boot, function(x) x[,v+n])
      pD <- sapply(model.null, function(x) x[,v])
      pS <- sapply(model.null, function(x) x[,v+n])
      
      ## Calculate the reproducibility-optimized test statistic based on the
      ## reproducibility-maximizing a1, a2 and k values and the corresponding FDR
      d <- model.original[,v] / (a1 + a2 * model.original[,v+n])
      pD <- pD/(a1 + a2 * pS)
      
      ## Free up memory
      rm(pS)
      gc()
      
      p <- calculateP(d, pD)
      FDR <- calculateFDR(d, pD, FALSE)
      
      ## Free up memory
      rm(pD)
      gc()
      
      names(p) <- names(FDR) <- rownames(data)
      out <- list(d=d, coef=model.original[,v], pvalue=p, FDR=FDR, a1=a1, a2=a2, k=NULL, R=NULL, Z=NULL, ztable=NULL)
      return(out)
      
    }
    
  })
  names(results) <- names[sel.terms]
  return(results)
}
