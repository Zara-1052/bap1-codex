# 29_residue/gene_rotations.R
# Score the independent confirmation of each mark separately.
# Twenty or fewer eligible genes may be too few to adjust the
# comparison successfully, even when a direct difference exists.
source("29_residue/rna_arms.R")
source("29_residue/location_contrasts.R")
without_one <- list(K36me2=c("all_me1","all_tri"),K36me3=c("all_me1","all_k"),
                    K27me1=c("all_tri","all_k"))
reference_code <- c(K36me2=6L,K36me3=5L,K27me1=3L)
contrast_fields <- c("early","adult","age","down","up","gene_model")
rotation_keys <- c("population","reference","method")
# Coding order is 4 for confirmed K27me1 decline, 2 for
# confirmed K36me3 decline and 1 for confirmed K36me2 rise.
confirmed_marks <- function(data,plan,rows) {
  x <- split_measurements(data,plan)[rows]
  me1 <- x$use_me1 < -.25 & x$held_me1 < -.25
  tri <- x$use_tri < -.1 & x$held_tri < -.1
  di <- x$use_k>.1 & x$held_k>.1
  code <- 4L*me1+2L*tri+di
  reverse <- cbind(K36me2=x$use_k < -.1 & x$held_k < -.1,
                   K36me3=x$use_tri>.1 & x$held_tri>.1,
                   K27me1=x$use_me1>.25 & x$held_me1>.25)
  once <- cbind(K36me2=xor(x$use_k>.1,x$held_k>.1),
                K36me3=xor(x$use_tri < -.1,x$held_tri < -.1),
                K27me1=xor(x$use_me1 < -.25,x$held_me1 < -.25))
  stopifnot(!any(reverse & once))
  list(code=code,reverse=reverse,once=once)
}
# Use all gene-level profiles for the unrestricted panel. The
# promoter and local changes require eligibility in the 701.
gene_readouts <- function(d,measurements) {
  keep <- rna_reserved(measurements$meta)
  beta <- gene_coefficients(measurements$meta[keep],measurements$raw[,keep])
  result <- cbind(as.data.table(beta),d[,.(down=as.numeric(adult_genotype_down),
      up=as.numeric(adult_genotype_up),gene_model=log2_adult_genotype,body_ac=ac_d,body_ub=ub_d)])
  for (mark in c("adult","ac")) {
    here <- d[[paste0(mark,"_local_delta")]]
    tss <- d[[paste0(mark,"_tss_delta")]]
    result[,(paste0(mark,c("_local","_start","_location"))) := list(here,tss,here-tss)]
  }
  result
}
# Keep the support threshold distinct from the earlier single
# selection. Each rotation needs ten actual genes in both arms
# and six chromosomes before fitting. Require effective size at
# least 15 in both, with maximum individual mass at most 0.15.
rotation_fit <- function(d,selected,comparison,rule,extra=character()) {
  stopifnot(!any(selected & comparison))
  if (min(sum(selected),sum(comparison))<10L ||
      min(uniqueN(d$chrom[selected]),uniqueN(d$chrom[comparison]))<6L)
     balance_failure("Fewer than 10 genes or 6 represented chromosomes")
  keep <- selected | comparison
  terms <- if (rule=="direct") character() else c(basic_gene,history_marks,if (rule=="plus") extra)
  x <- if (length(terms)) as.matrix(d[keep,..terms]) else matrix(0L,sum(keep),0L)
  fit <- tryCatch(overlap_weights(selected[keep],x),BalanceFailure=function(e)e)
  if (inherits(fit,"BalanceFailure")) {
    # A failed logistic iteration alone does not demonstrate
    # complete separation. Search for a linear separator by
    # minimizing the squared shortfall from unit signed margin.
    # Accept this diagnosis only if every individual margin is
    # strictly positive. It never supplies analysis weights.
    z <- scale(x)
    z <- z[,apply(z,2L,function(v)all(is.finite(v))),drop=FALSE]
    design <- cbind(intercept=1,z)*(2L*selected[keep]-1L)
    shortfall <- function(beta)pmax(1-as.numeric(design%*%beta),0)
    separator <- optim(rep(0,ncol(design)),function(b)sum(shortfall(b)^2),
          function(b)-2*as.numeric(crossprod(design,shortfall(b))),method="BFGS",
          control=list(maxit=5000,reltol=1e-12))
    margin <- min(design%*%separator$par)
    if (margin>0)
      stop(structure(list(message="Perfect separation or prediction detected, parameter may not be identified",
          call=NULL,margin=margin,native=conditionMessage(fit),terms=colnames(design),beta=separator$par),
          class=c("BalanceFailure","error","condition")))
    stop(fit)
  }
  w <- matrix(0,nrow(d),2L)
  w[keep,] <- cbind(fit$high,fit$low)
  ess <- 1/colSums(w^2)
  if (min(ess)<15 || max(w)>.15) balance_failure("Fewer than 15 effective genes or maximum weight above .15")
  if (length(terms)) stopifnot(max(abs(crossprod(fit$high-fit$low,x)))<1e-6)
  stats <- data.table(upper_ess=ess[1],lower_ess=ess[2],max_weight=max(w),
                       smd=max(c(0,abs(fit$balance$weighted_smd))))
  list(w=w,stats=stats)
}
# Omit each gene from both means and rescale its remaining arm.
# This is influence with fixed weights. The model is not refitted.
omitting_genes <- function(values,w) {
  y <- as.matrix(values)
  means <- crossprod(w,y)
  direct <- means[1L,]-means[2L,]
  upper <- (matrix(means[1L,],nrow(y),ncol(y),byrow=TRUE)-y*w[,1L])/(1-w[,1L])
  lower <- (matrix(means[2L,],nrow(y),ncol(y),byrow=TRUE)-y*w[,2L])/(1-w[,2L])
  dropped <- upper-lower
  limits <- c(direct,apply(dropped,2L,min),apply(dropped,2L,max))
  names(limits) <- c(names(values),paste0(names(values),"_least"),paste0(names(values),"_largest"))
  as.data.table(as.list(limits))
}
