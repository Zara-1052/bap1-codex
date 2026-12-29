# 26_background/section_26c2_rank_ties.R
# Does last-bit rounding affect rank correlation when fragment ratios tie?
# Unit: each tested 1 Mb window and two matched date profiles.
# Inputs: 26c signed maps, per-date depths and correlation definitions.
# Outputs: tables/maps/ rank changes under the original log2 primitive
# and rank correlation from the raw rational ratios.
# Working directory: research/R
# Rscript 26_background/section_26c2_rank_ties.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
out <- "26_background/tables/maps"
profiles <- fread(file.path(out,"regional_maps_1mb_by_date.tsv.gz"))
totals <- fread(file.path(out,"date_totals.tsv"))
comparisons <- fread(file.path(out,"regional_maps_correlations.tsv"))
d <- merge(profiles,totals,by=c("mark","date"))

# 26c2.1  Compare the two arithmetic paths to the same order ----
# At a fixed date, library depths and the centering shift are constants.
# Equal values of (2m+1)/(2c+1) should therefore receive the same rank.
# Reuse only the original floating-point log2 operation to reproduce its
# rounding, then determine every rank and correlation explicitly in R.
np <- reticulate::import("numpy",convert=FALSE)
original_log2 <- function(x) as.numeric(reticulate::py_to_r(np$log2(x)))
d[,legacy:=original_log2(((m+.5)/dm)/((c+.5)/dc))-
           original_log2((sum(m)/dm[1])/(sum(c)/dc[1])),by=.(mark,date)]
d[,ratio:=(2*m+1)/(2*c+1)]
d <- d[quiet_bp>=200000L]
d[,c("rank_r","rank_old","rank_ratio"):=list(rank(lr),rank(legacy),rank(ratio)),by=.(mark,date)]
changed <- d[rank_r!=rank_old | rank_r!=rank_ratio]
print(changed[,.(mark,date,chrom,mb,m,c,rank_r,rank_old,rank_ratio)])
write_precise(changed,file.path(out,"rank_changes.tsv"))

# 26c2.2  Compute rank correlations without mixing the three conventions ----
# Across multiple dates the pooled values no longer have a common
# denominator. Keep the date-average calculation on its log scale.
date_maps <- dcast(d,chrom+mb~mark+date,value.var=c("legacy","lr","ratio"),sep=" ")
outcomes <- comparisons[kind!="date_mean_vs_ub"]
for (k in c("legacy","lr","ratio")) {
  correlations <- vapply(seq_len(nrow(outcomes)),function(i) {
    a <- date_maps[[paste(k,outcomes$a[i])]]
    b <- date_maps[[paste(k,outcomes$b[i])]]
    stopifnot(length(a)==outcomes$n_bins[i],length(b)==outcomes$n_bins[i])
    cor(a,b,method="spearman")
  },0)
  outcomes[,(k):=correlations]
}
stopifnot(all(outcomes$spearman==outcomes$lr))
outcomes[,change:=ratio-legacy]
print(outcomes[change!=0,.(a,b,legacy,lr,ratio,change)])
write_precise(outcomes,file.path(out,"rank_consequences.tsv"))
cat("Saved the exact historical ranks and ties in",out,"\n")
