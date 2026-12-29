# 46_ring_dna/pool_effects.R
# Estimate contrasts on one outcome per measured pool. Use separate sex and
# adult batch terms here. Chapter 41 instead used joint adult strata.
source("45_acquisition/genomic_intervals.R")
dna_marks <- c("mc","hmc","total")
dna_groups <- c("P12_ctrl","P12_mut","adult_ctrl","adult_mut")
# Input is 16 rows in pool order, columns are regions, groups or contrasts.
age_comparisons <- function(y,pools,invalid_first_fit=FALSE) {
  y <- as.matrix(y)
  stopifnot(nrow(y)==16,all(is.finite(y)),all(pools$condition==rep(c("control","mutant"),each=4,times=2)),
            all(pools$stage==rep(c("P12","adult"),each=8)))
  age_fit <- function(stage) {
    i <- which(pools$stage==stage)
    v <- y[i, ,drop=FALSE]
    x <- cbind(intercept=1,mutant=as.numeric(pools$condition[i]=="mutant"),
               male=as.numeric(pools$sex[i]=="male"))
    if (stage=="adult") x <- cbind(x,batch2=as.numeric(pools$batch[i]==2))
    inverse <- solve(crossprod(x))
    df <- nrow(x)-ncol(x)
    beta <- inverse %*% t(x) %*% v
    noise <- colSums((v-x%*%beta)^2)/df
    direct <- colMeans(v[5:8,,drop=FALSE])-colMeans(v[1:4,,drop=FALSE])
    stopifnot(max(abs(beta[2, ]-direct))<1e-8)
    # Evaluate both genotype levels at the SAME average covariates.
    # Subtraction makes the intercept, sex and batch entries exactly zero.
    control <- c(1,0,rep(.5,ncol(x)-2L))
    mutant <- c(1,1,rep(.5,ncol(x)-2L))
    difference <- mutant-control
    # Historical diagnostic only. The first implementation left half the
    # sex coefficient and half the adult batch coefficient in a difference.
    if (invalid_first_fit) difference[-(1:2)] <- .5
    measure <- function(contrast) {
      list(value=as.numeric(contrast %*% beta),
           variance=noise*as.numeric(crossprod(contrast,inverse%*%contrast)),df=df)
    }
    list(genotype=measure(difference),control=measure(control),mutant=measure(mutant))
  }
  first <- age_fit("P12")
  last <- age_fit("adult")
  interaction <- function(a,b) {
    variance <- a$variance+b$variance
    denominator <- a$variance^2/a$df+b$variance^2/b$df
    df <- ifelse(denominator>0,variance^2/denominator,0)
    list(value=b$value-a$value,variance=variance,df=df)
  }
  results <- list(P12=first$genotype,adult=last$genotype,
    age_interaction=interaction(first$genotype,last$genotype),
    age_ctrl=interaction(first$control,last$control),age_mut=interaction(first$mutant,last$mutant))
  out <- list()
  for (name in names(results)) {
    fit <- results[[name]]
    se <- sqrt(fit$variance)
    margin <- qt(.975,ifelse(fit$df>0,fit$df,NA_real_))*se
    out[[name]] <- fit$value
    out[[paste0(name,"_se")]] <- se
    out[[paste0(name,"_lo")]] <- fit$value-margin
    out[[paste0(name,"_hi")]] <- fit$value+margin
  }
  for (i in seq_along(dna_groups)) out[[dna_groups[i]]] <- colMeans(y[4L*(i-1L)+1:4,,drop=FALSE])
  for (k in 1:2) {
    keep <- which(pools$stage=="adult" & pools$batch==k & pools$condition=="control")
    out[[paste0("batch",k)]] <- colMeans(y[keep+4,,drop=FALSE])-colMeans(y[keep,,drop=FALSE])
  }
  agrees <- function(a,b) max(abs(a-b))<1e-7
  stopifnot(agrees(out$age_ctrl,out$adult_ctrl-out$P12_ctrl),agrees(out$age_mut,out$adult_mut-out$P12_mut),
            agrees(out$age_interaction,out$adult-out$P12))
  if (!invalid_first_fit) stopifnot(agrees(out$P12,out$P12_mut-out$P12_ctrl),
     agrees(out$adult,out$adult_mut-out$adult_ctrl),agrees(out$age_interaction,out$age_mut-out$age_ctrl),
     agrees(out$adult,(out$batch1+out$batch2)/2))
  as.data.frame(out,row.names=NULL)
}

# Inputs have one row per genomic feature and one column per statistic.
# Return full and 19 omitted-chromosome means. Leave an empty arm missing.
omit_chromosome <- function(chr,y) {
  y <- as.matrix(y)
  id <- match(chr,autosomes)
  counts <- tabulate(id,nbins=19)
  numerator <- matrix(0,19L,ncol(y),dimnames=list(autosomes,colnames(y)))
  observed <- rowsum(y,id)
  numerator[as.integer(rownames(observed)), ] <- observed
  n <- c(length(id),length(id)-counts)
  jack_totals(numerator) / ifelse(n>0L,n,NA_real_)
}

# Column order is sample, then modification within each sample in 46h.
# Return a matrix with one row per modification and the 16 named columns.
pool_matrix <- function(means,pools) {
  out <- matrix(means,nrow=3L,ncol=nrow(pools))
  dimnames(out) <- list(dna_marks,pools$sample_id)
  out
}
