# 29_gene_timing/timing_weights.R
# Re-estimate the two outer quarters and unpenalized balance
# model for each of the same 36 disjoint H3K36 assignments.
source("29_gene_timing/timing_models.R")
gene_rotation <- function(x,assays,group,extra,index) {
  pair <- k36_roles()[[index]]
  me2 <- assays$k36me2
  me3 <- assays$k36me3
  change <- me2[,2L,]-me2[,1L,]
  d <- copy(x)
  d[,score:=rowMeans(change[,pair$selected])]
  d[,k36_baseline:=rowMeans(me2[,1L,pair$control])]
  d[,tri_baseline:=rowMeans(me3[,1L,pair$control])]
  arms <- outer_quarters(d,"score")
  design <- timing_design(arms$d,"base")
  # The same physical distance can mean different things for genes
  # of different lengths. Add both length and fractional position.
  for (column in c("lnbp","pos")) {
    y <- arms$d[[column]]
    design <- cbind(design,y,y^2)
    colnames(design)[ncol(design)-1:0] <- c(column,paste0(column,"_sq"))
  }
  if (group=="normal") extra <- c(trap_groups,extra)
  if (length(extra)) design <- cbind(design,as.matrix(arms$d[,..extra]))
  key <- data.table(contrast=group,split=index-1L)
  fit <- tryCatch(overlap_weights(arms$high,design),BalanceFailure=function(e)e)
  membership <- list(landmark=arms$d$landmark,high=arms$high,columns=colnames(design),
                    limits=c(arms$lower,arms$upper))
  if (inherits(fit,"BalanceFailure"))
    return(list(failed=cbind(key,reason=conditionMessage(fit)),membership=membership))
  w <- matrix(0,nrow(x),2L,dimnames=list(x$landmark,c("high","low")))
  w[arms$rows,] <- cbind(fit$high,fit$low)
  diff <- w[,1L]-w[,2L]
  membership$upper <- fit$high
  membership$lower <- fit$low
  support <- cbind(key,data.table(n=nrow(d),upper=sum(arms$high),lower=sum(!arms$high),
        ess_high=1/sum(fit$high^2),ess_low=1/sum(fit$low^2),
        max_smd=max(abs(fit$balance$weighted_smd)),selected=sum(diff*d$score),
        held=sum(diff*rowMeans(change[,pair$checked])),
        age_RNA=sum(diff*d$log2_genotype_age_interaction),adult_RNA=sum(diff*d$log2_adult_genotype),
        early_RNA=sum(diff*d$log2_early_genotype)))
  list(weights=w,membership=membership,support=support)
}
gene_assignment <- function(d,group,extra=character(),workers=1L) {
  panels <- k36_panels(d,six=TRUE)
  fits <- parallel::mclapply(seq_along(k36_roles()),function(i)
      gene_rotation(d,panels,group,extra,i),mc.cores=workers)
  bad <- which(!vapply(fits,is.list,TRUE))
  if (length(bad)) stop(group," split ",bad[1L]-1L," ",fits[[bad[1L]]])
  valid <- Filter(Negate(is.null),lapply(fits,"[[","weights"))
  if (!length(valid)) stop("No supported K36 allocation for ",group)
  weights <- Reduce("+",valid)/length(valid)
  stopifnot(all(abs(colSums(weights)-1)<1e-10))
  diagnostics <- rbindlist(lapply(fits,"[[","support"))
  errors <- rbindlist(lapply(fits,"[[","failed"))
  if (!nrow(errors)) errors <- data.table(contrast=character(),split=integer(),reason=character())
  list(weights=weights,support=diagnostics,errors=errors,
       membership=lapply(fits,"[[","membership"))
}
