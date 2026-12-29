# 29_position/section_29ps04_actual_pairs.R
# What changes when each pair supplies its own H3K27me3 denominator?
# Unit    a pair of 25 kb blocks selected in one of 36 rotations of the K36 samples
# Inputs  29c15 retained-block count densities and 29ps03 fitted assignments
# Outputs 29_position/tables/ pair-level shares, observed-only masks, effective sizes and forced library moments
# From research/R in mariner_env run
# Rscript 29_position/section_29ps04_actual_pairs.R

library(data.table)
setDTthreads(1L)
source("29_position/pair_effects.R")
out <- position_root

# 29ps04.1  Inspect all rotations of one gene ----
# Share = high density divided by high plus low, in percent.
# A zero denominator contributes half in the primary analysis.
# Reversing the order of averaging and division generally gives
# a different result, even for identical positions and weights.
first <- readRDS(paste0(pair_prefix("initial"),"positions.rds"))
data <- position_data("initial")
d <- data$blocks
i <- which(first$gene==first$gene[1L])
h <- match(first$high[i],d$block)
l <- match(first$low[i],d$block)
signal <- data$signal$adult[,1L]
example <- first[i,.(gene,split,high,low,sequence_none_raw)]
example[,high_density:=signal[h]]
example[,low_density:=signal[l]]
example[,percent:=ifelse(high_density+low_density==0,50,100*high_density/(high_density+low_density))]
weight <- example$sequence_none_raw/sum(example$sequence_none_raw)
before <- sum(weight*example$percent)
after <- 100*sum(weight*signal[h])/sum(weight*(signal[h]+signal[l]))
print(head(example))
cat("Average of shares",before,"share after pooling",after,"\n")
write_precise(example,file.path(out,"example_pair_shares.tsv"))

# 29ps04.2  Require common support across the 16 H3K27me3 libraries ----
# An empty pair in either age removes the pair from both ages
# in the observed-only sensitivity. Drop no additional genes
# based on a non-H3K27me3 signal.
for (stage in pair_stages) {
  data <- position_data(stage)
  d <- data$blocks
  plans <- pair_settings(stage)
  prefix <- pair_prefix(stage)
  pairs <- readRDS(paste0(prefix,"positions.rds"))
  h <- match(pairs$high,d$block)
  l <- match(pairs$low,d$block)
  stopifnot(!anyNA(h),!anyNA(l),all(d$id[h]==pairs$gene & d$id[l]==pairs$gene))
  genes <- d[h[pairs$split==0L],.(id,name,chrom)]
  index <- match(pairs$gene,genes$id)
  stopifnot(!anyDuplicated(genes$id),!anyNA(index),uniqueN(genes$chrom)==19L)
  measurements <- lapply(data$signal[marker_set(stage)],pair_fraction,h=h,l=l)
  complete <- rowSums(!measurements$early$present)==0 & rowSums(!measurements$adult$present)==0
  support <- pairs[,.(gene,split,high,low)]
  support[,c("missing_early","missing_adult","observed"):=
     list(rowSums(!measurements$early$present),rowSums(!measurements$adult$present),complete)]
  print(support[,.(pairs=.N,genes=uniqueN(gene)),by=observed])
  write_precise(support,paste0(prefix,"coverage.tsv.gz"))

  # 29ps04.3  Check the direct 50% constraints before evaluating outcomes ----
  # If a sample supplied a share constraint, its weighted mean
  # must be 50. The observed-only filter can disturb this
  # equality, so also record the post-filter values separately.
  weights <- summaries <- forced <- list()
  valid <- plans$grid[setting %in% names(pairs)]
  for (j in seq_len(nrow(valid))) {
    spec <- valid[j]
    for (zero in c("half","observed")) {
      w <- pair_mass(pairs[[spec$setting]],pairs$split,if (zero=="observed") complete)
      mass <- as.vector(rowsum(w,index))
      id <- paste(spec$setting,zero)
      weights[[id]] <- w
      summaries[[id]] <- cbind(spec,zero=zero,pairs=sum(w>0),genes=sum(mass>0),
                     effective=1/sum(mass^2),validated=sum(pairs$validated*w))
      if (!spec$share_adjustment) next
      constrained <- c(if (spec$baseline!="none") age_names,plans$terms[[spec$rule]])
      for (mark in constrained) {
        y <- measurements[[mark]]$percent
        if (mark %in% age_names) y <- y[,halves[[spec$baseline]][1:2],drop=FALSE]
        avg <- as.numeric(crossprod(w,y))
        if (zero=="half") stopifnot(max(abs(avg-50))<1e-7)
        forced[[length(forced)+1L]] <- data.table(sample=colnames(y),average=avg,marker=mark,
                                                   setting=spec$setting,zero=zero)
      }
    }
  }
  audit <- rbindlist(forced)
  setnames(audit,"sample","key")
  print(audit[,.(library_checks=.N,largest_gap=max(abs(average-50))),by=zero])
  write_precise(audit[zero=="half",!"zero"],paste0(prefix,"constraints.tsv.gz"))
  write_precise(audit[zero=="observed"],paste0(prefix,"after_filter.tsv.gz"))
  summary <- rbindlist(summaries)
  write_precise(summary,paste0(prefix,"pair_support.tsv"))
  saveRDS(list(genes=genes,index=index,weights=weights,support=summary,
              assays=lapply(measurements,"[[","percent"),metadata=data$samples,
              plan=plans$terms),paste0(prefix,"measured.rds"))
}
cat("Saved measured shares and complete-pair support in",out,"\n")
