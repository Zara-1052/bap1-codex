# 56_flanks/flank_fits.R
# Three designs use the same 4,096 words and retain the original
# score scale. Return every fit with and without each chromosome.
source("56_flanks/flank_inputs.R")
flank_deletions <- function(cells) {
  loc <- as.integer(rownames(cells))+1L
  stopifnot(!anyDuplicated(loc),all(loc %in% seq_len(19L*4096L)))
  totals <- lapply(colnames(cells),function(field) {
    block <- matrix(0,4096L,19L)
    block[loc] <- cells[,field]
    total <- rowSums(block)
    t(cbind(total,total-block))
  })
  names(totals) <- colnames(cells)
  totals
}

# The difference in marginal modification equals forward-only minus
# reverse-only. Regress its sum on each written word with weight n.
# This is equivalent to one row per CpG in a linear regression.
flank_points <- function(design,counts,check) {
  n <- counts$n
  positive <- counts$forward-counts$reverse
  xy <- positive%*%design
  beta <- matrix(0,nrow(n),ncol(design))
  for (j in seq_len(nrow(n))) {
    xx <- crossprod(design,design*n[j,])
    if (kappa(xx,exact=TRUE)>1e5) return("ill conditioned standard model")
    beta[j,] <- 100*solve(xx,xy[j,])
  }
  if (check) {
    i <- n[1,]>0
    fit <- lm.wfit(design[i,],100*positive[1,i]/n[1,i],w=n[1,i])
    stopifnot(max(abs(beta[1,]-fit$coefficients))<1e-7)
  }
  colnames(beta) <- colnames(design)
  beta
}

# Conditional on discordance, estimate a separate log odds slope
# in each chromosome omission. Stop when the maximum absolute score
# over all omissions is below the original 1e-7 criterion.
flank_odds <- function(design,counts,check) {
  positive <- counts$forward
  mass <- positive+counts$reverse
  if (min(rowSums(mass))<30 || qr(design)$rank<ncol(design)) return("insufficient discordance")
  beta <- matrix(0,nrow(mass),ncol(design))
  for (step in 1:40) {
    probability <- plogis(tcrossprod(beta,design))
    score <- (positive-mass*probability)%*%design
    if (max(abs(score))<1e-7) break
    weight <- mass*probability*(1-probability)
    for (j in seq_len(nrow(mass))) {
      curvature <- crossprod(design,design*weight[j,])
      if (kappa(curvature,exact=TRUE)>1e6) return("ill conditioned")
      beta[j,] <- beta[j,]+solve(curvature,score[j,])
    }
  }
  if (max(abs(score))>=1e-7) stop("Score iteration did not converge")
  if (max(abs(beta))>10) return("unbounded model")
  if (check) {
    available <- mass[1,]>0
    fit <- glm.fit(design[available,],positive[1,available]/mass[1,available],
                   weights=mass[1,available],family=quasibinomial())
    stopifnot(fit$converged,max(abs(beta[1,]-fit$coefficients))<1e-6)
  }
  colnames(beta) <- colnames(design)
  beta/log(2)
}
# The additive and residual terms enter the same model. A_after_bases
# comes from a different fit conditioning on all nine individual bases.
estimate_flanks <- function(cells,designs,check=FALSE,odds=TRUE) {
  counts <- flank_deletions(cells)
  use <- if (odds) flank_methods else "points"
  result <- array(NA_real_,c(20,length(use),length(flank_fields)),
                  dimnames=list(c("full",autosomes),use,flank_fields))
  for (method in use) {
    fit <- if (method=="points") flank_points else flank_odds
    models <- lapply(designs,fit,counts=counts,check=check)
    bad <- which(vapply(models,is.character,TRUE))
    if (length(bad)) return(models[[bad[1]]])
    partition <- models$partition
    result[,method,] <- cbind(models$original,partition[,c("additive","residual")],
            partition[,"additive"]-partition[,"residual"],models$bases[,"A"])
  }
  stopifnot(all(is.finite(result)))
  result
}
