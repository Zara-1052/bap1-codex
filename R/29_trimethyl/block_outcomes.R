# 29_trimethyl/block_outcomes.R
# Regroup positions by retained gene before computing shares.
# Resample whole chromosomes for all outcomes and comparisons.
source("29_visibility/reference_models.R")
pair_matrix <- function(record,n) {
  w <- matrix(0,n,2L)
  w[record$h,1L] <- record$mass
  w[record$l,2L] <- record$mass
  w
}
validated <- function(d,pieces,measurements,keep,draws) {
  checks <- list()
  for (sample in 1:6) {
    eligible <- which(vapply(k36_roles(),function(p) sample %in% p$checked,TRUE))
    stopifnot(length(eligible)==12L)
    w <- Reduce("+",pieces[eligible])/12
    w[!keep,] <- 0
    stopifnot(abs(diff(colSums(w)))<1e-9)
    signed <- w[,1L]-w[,2L]
    change <- vapply(measurements,function(x)x[,6L+sample]-x[,sample],numeric(nrow(d)))
    value <- as.numeric(crossprod(signed,change))/sum(w[,1L])
    boot <- chromosome_totals(signed*change,d$chrom,draws)/as.vector(chromosome_totals(w[,1L],d$chrom,draws))
    checks[[sample]] <- list(value=value,boot=boot)
  }
  scores <- do.call(cbind,lapply(checks,"[[","value"))
  colnames(scores) <- paste0("id_",1:6)
  boot <- Reduce("+",lapply(checks,"[[","boot"))/6
  ci <- apply(boot,2L,probability_limits)
  cbind(marker=names(measurements),estimate=rowMeans(scores),chr_low=ci[1L,],chr_high=ci[2L,],
         lower=apply(scores,1L,min),upper=apply(scores,1L,max),as.data.table(scores))
}

# For each age and scale return library values and the same
# values in each resampled chromosome set.
paired_levels <- function(data,w,half,draws) {
  d <- data$blocks
  group <- gene_terms(d,w)
  q <- group$genes
  use <- if (half=="none") 1:8 else halves[[opposite[[half]]]]
  result <- list()
  for (age in c("early","adult")) {
    y <- data$signal[[age]][,use]
    meta <- data$samples[[age]][use]
    arms <- gene_arms(y,w,group$sum_by)
    total <- arms[,1L,]+arms[,2L,]
    share <- 100*arms[,1L,]/total
    share[total==0] <- 50
    v <- colSums(q$mass*share)
    b <- chromosome_totals(q$mass*share,q$chrom,draws)/as.vector(chromosome_totals(q$mass,q$chrom,draws))
    result[[age]] <- list(share=list(value=v,boot=b,meta=meta))
    for (scale in c("ratio","meanlog")) {
      pair <- population_contrast(y,w[,1L],w[,2L],d$chrom,draws,scale,.025)
      result[[age]][[scale]] <- list(value=pair$value,boot=pair$boot,meta=meta)
    }
  }
  result
}
# Subtract the earlier matching specification in each library
# before estimating the genotype and age interactions.
genotype_comparisons <- function(levels,label,previous=NULL) {
  records <- samples <- list()
  for (scale in c("share","ratio","meanlog")) {
    fits <- list()
    for (age in c("early","adult")) {
      pair <- levels[[age]][[scale]]
      if (!is.null(previous)) {
        reference <- previous[[age]][[scale]]
        stopifnot(identical(pair$meta$key,reference$meta$key))
        pair$value <- pair$value-reference$value
        pair$boot <- pair$boot-reference$boot
      }
      fit <- reference_fit(pair$value,pair$meta,pair$boot)
      if (!is.null(previous)) fit$row[,c("first","second","unpaired_low","unpaired_high"):=NULL]
      fits[[age]] <- fit
      id <- cbind(label,outcome=age,scale=scale)
      records[[length(records)+1L]] <- cbind(id,fit$row)
      samples[[length(samples)+1L]] <- cbind(id,pair$meta[,.(sample=key,condition,sex,collection)],measure=pair$value)
    }
    records[[length(records)+1L]] <- cbind(label,outcome="adult_minus_early",scale=scale,
                                    reference_age(fits$early,fits$adult))
  }
  list(rows=rbindlist(records,fill=TRUE),samples=rbindlist(samples))
}
