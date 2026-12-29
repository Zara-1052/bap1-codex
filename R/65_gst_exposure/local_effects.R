# 65_gst_exposure/local_effects.R
# All effects are differences between mean percentage changes. A gene
# with more measured CpGs still has a single vote in each group.
effect_size <- function(d,flag,mark) {
  x <- d[[flag]]
  y <- d[[mark]]
  stopifnot(is.logical(x),!anyNA(x),all(is.finite(y)))
  contrast <- function(use) mean(y[x & use])-mean(y[!x & use])
  gap <- contrast(rep(TRUE,length(x)))
  removed <- vapply(autosomes,function(ch) contrast(d$chrom!=ch),numeric(1))
  margin <- omit_width(removed)
  summary <- data.frame(flag,mark,gain_n=sum(x),other_n=sum(!x),gain_mean=mean(y[x]),
     other_mean=mean(y[!x]),gap,lo=gap-margin,hi=gap+margin,
     gain_positive=sum(y[x]>0),other_positive=sum(y[!x]>0))
  list(summary=summary,omitted=data.frame(flag,mark,chromosome=autosomes,contrast=removed))
}

# Give each laboratory pool a single fraction per interval, using
# the same denominator across classified and total modification.
pool_percentages <- function(rows,mark,samples) {
  depth <- as.matrix(rows[paste0(samples$sample_id,"_total_c")])
  amount <- as.matrix(rows[paste0(samples$sample_id,"_",mark)])
  stopifnot(all(depth>0),all(amount>=0),all(amount<=depth))
  rate <- 100*amount/depth
  colnames(rate) <- samples$sample_id
  rate
}
compare_pools <- function(d,mark,flag,samples) {
  x <- d[[flag]]
  rates <- pool_percentages(d,mark,samples)
  ctrl <- samples[samples$condition=="control",]
  mut <- samples[samples$condition=="mutant",]
  stopifnot(all(ctrl$sex==mut$sex),all(ctrl$batch==mut$batch))
  change <- rates[,mut$sample_id]-rates[,ctrl$sample_id]
  stopifnot(max(abs(rowMeans(change)-d[[paste0(mark,"_delta")]]))<1e-7)
  a <- colMeans(change[x,,drop=FALSE])
  b <- colMeans(change[!x,,drop=FALSE])
  per_pair <- data.frame(sex=ctrl$sex,batch=ctrl$batch,control=ctrl$sample_id,
      mutant=mut$sample_id,flag,mark,n_gain=sum(x),n_other=sum(!x),
      gain_mean=a,other_mean=b,contrast=a-b,row.names=NULL)
  # Independent source route. First contrast gains and other genes
  # within each pool, then fit the pool design or subtract matched values.
  pool_difference <- colMeans(rates[x,,drop=FALSE])-colMeans(rates[!x,,drop=FALSE])
  design <- samples
  design$change <- pool_difference
  fit <- lm(change~sex+factor(batch)+condition,data=design)
  v <- unname(pool_difference[mut$sample_id]-pool_difference[ctrl$sample_id])
  stopifnot(max(abs(v-per_pair$contrast))<1e-12,
            abs(coef(fit)["conditionmutant"]-mean(v))<1e-12)
  interval <- t.test(v)$conf.int
  effect <- data.frame(mark,gap=mean(v),min=min(v),max=max(v),lo=interval[1],hi=interval[2])
  list(contrasts=per_pair,effect=effect,design=design,model=model.matrix(fit),beta=coef(fit))
}
