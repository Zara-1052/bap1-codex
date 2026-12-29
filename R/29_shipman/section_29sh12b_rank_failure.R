# 29_shipman/section_29sh12b_rank_failure.R
# Why did the original paired-reference analysis stop on an earlier estimate?
# Unit    one 10 kb assignment and a matched IP minus input contrast
# Inputs  29sh03 assay measurements, 29sh04 retained memberships and 29sh12 full-precision results
# Outputs earlier single-precision membership, the reconstructed stopping comparison and its complete sensitivity
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh12b_rank_failure.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_shipman/input_profiles.R")
profiles <- readRDS(file.path(out,"deposited.rds"))
counts <- readRDS(file.path(out,"sampled.rds"))
selectors_used <- fread(file.path(out,"selectors.tsv"))[condition=="QuiKO"]
filters <- c("mq3","mq30","dedup")
source("29_shipman/reference_contrasts.R")
source("shared/measurements.R")
earlier <- file.path(out,"historical")
dir.create(earlier,showWarnings=FALSE)
corrected <- fread(file.path(out,"shipman_subset_contrasts.tsv"))
prior <- fread(file.path(out,"shipman_input_effects.tsv"))[IP=="resampled"]
keys <- c("region","selector","selector_rep","match","method","index")

# 29sh12b.1  Reconstruct the failed precision choice ----
# The earlier code took a row mean before promoting float32 data to
# double. At a repeated quintile edge, this can reassign an otherwise
# identical window. The selector's own quantiles also used single
# precision. The reference version in 29sh04 promotes the signals first.
single_cutoff <- function(values,p) {
  v <- sort(values)
  position <- float32((length(v)-1L)*float32(p))
  i <- floor(position)+1L
  h <- position-floor(position)
  gap <- float32(v[i+1L]-v[i])
  ifelse(h<.5,float32(v[i]+float32(gap*h)),float32(v[i+1L]-float32(gap*(1-h))))
}
legacy_selection <- function(grid,selector,other) {
  bins <- covariate_groups(grid,float32(rowMeans(other)))
  limits <- single_cutoff(selector,c(.1,.9))
  hi <- selector>=limits[2L]
  lo <- selector<=limits[1L]
  methods <- c("adjusted","nearby","gc","unadjusted")
  w <- lapply(methods,function(method) extreme_weights(bins$rows,hi,lo,method))
  list(limits=limits,high=hi,low=lo,other=bins$rows$other,weights=setNames(w,methods))
}

# 29sh12b.2  Retain the first discrepant comparison in historical order ----
# A failed assertion originally ended the calculation. Additional rows
# below are an extension to quantify the consequence of that choice.
fits <- ranking <- changed <- list()
for (i in seq_len(nrow(selectors_used))) {
  tag <- selectors_used[i]
  id <- with(tag,choice_id(region,condition,selector,rep))
  plan <- readRDS(file.path(out,"matches",paste0(id,".rds")))
  rows <- plan$row0+1L
  grid <- profiles$grid[rows]
  channels <- cell_profiles(profiles,rows,"QuiKO")
  marker <- tag$selector
  other <- channels[[setdiff(selectors,marker)]]
  old <- legacy_selection(grid,channels[[marker]][,tag$rep],other)
  saveRDS(old,file.path(earlier,paste0(id,".rds")))
  if (tag$rep==1L) {
    reassigned <- old$other!=plan$features$other
    ranking[[id]] <- data.table(region=tag$region,selector=marker,n=nrow(grid),changes=sum(reassigned))
    if (any(reassigned)) changed[[id]] <- cbind(grid[reassigned,.(row0,chrom,start,end)],region=tag$region,
       selector=marker,before=old$other[reassigned],after=plan$features$other[reassigned],
       signal_float=float32(rowMeans(other)[reassigned]),signal_double=rowMeans(other)[reassigned])
  }
  for (adjust in names(old$weights)) {
    weights <- old$weights[[adjust]]
    for (rule in c("mq30","mq3","dedup")) {
      signal <- paired_signal(counts,rows,rule)
      result <- profile_ratios(grid$chrom,weights,signal)
      initial <- mean(result$log2_ratio[c(3,5,6)])-mean(result$log2_ratio[c(1,2,4)])
      ref <- prior[region==tag$region & selector==tag$selector & rep==tag$rep & match==adjust & filter==rule,effect]
      stopifnot(length(ref)==1L)
      failed <- abs(initial-ref)>1e-8+1e-7*abs(ref)
      desc <- data.table(region=tag$region,selector=marker,selector_rep=tag$rep,match=adjust,
           method=rule,n=length(rows),upper=sum(weights$high>0),lower=sum(weights$low>0))
      fits[[paste(id,adjust,rule)]] <- cbind(desc,three_sample_contrast(result),
              six=initial,required=ref,prior_check_failed=failed)
    }
  }
  cat(id,"legacy assignments and effects recovered.\n")
}
reports <- rbindlist(fits)
first_failure <- which(reports$prior_check_failed)[1L]
reports[,execution:=fcase(.I<first_failure,"before check stopped",
        .I==first_failure,"first discrepancy",default="extension after failure")]
print(reports[first_failure,.(region,selector,selector_rep,match,method,six,required)])
print(rbindlist(ranking))
write_precise(rbindlist(ranking),file.path(earlier,"rank_counts.tsv"))
write_precise(rbindlist(changed),file.path(earlier,"rank_changes.tsv"))
write_precise(reports,file.path(earlier,"earlier_contrasts.tsv"))

# 29sh12b.3  Pair every affected point and interval ----
# Membership, genomic uncertainty and the six-sample comparison can
# change independently. A sign change across zero is recorded at full
# precision even if the interval spans zero under both procedures.
d <- merge(reports,corrected,by=keys,suffixes=c("_before","_after"))
d[,change:=estimate_after-estimate_before]
d[,sign_changed:=sign(estimate_after)!=sign(estimate_before)]
d[,interval_changed:=(chr_low_after>0)!=(chr_low_before>0) | (chr_high_after<0)!=(chr_high_before<0)]
print(d[,.(n=.N,different=sum(change!=0),max_abs=max(abs(change)),sign=sum(sign_changed),
            uncertainty=sum(interval_changed)),by=index])
write_precise(d,file.path(earlier,"rank_consequences.tsv"))
cat("Saved the failed and post-failure comparisons in",earlier,"\n")
