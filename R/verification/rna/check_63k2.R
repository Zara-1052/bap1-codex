# From research/R   Rscript verification/rna/check_63k2.R
source("verification/rna/retention_checks.R")
source("shared/precision.R")
corrected <- file.path(chapter,"corrected","continuous_flank")
whole <- read_tsv(file.path(chapter,"initial"),"pair_odds")
results <- list()
for (name in c("ring1b_pairs","ring1b_pooled","ring1b_direct_contrast")) {
  before <- read_tsv(tables,name)
  after <- read_tsv(corrected,name)
  stopifnot(identical(before,read_tsv("verification/rna/iterations/63k_repeat",name)),
            identical(after,read_tsv("verification/rna/iterations/63k_continuous",name)))
  changed <- before$convention=="reads_both_mates_with_dups" & before$flank=="A"
  stopifnot(identical(before[!changed,],after[!changed,]))
  values <- switch(name,ring1b_pairs="odds_ratio",ring1b_pooled="pooled_or",
                   ring1b_direct_contrast="or_i2i4_vs_i6i10")
  label <- switch(name,ring1b_pairs="pair",ring1b_pooled="set",ring1b_direct_contrast=NULL)
  current <- data.frame(table=name,group=if (is.null(label)) "direct" else before[[label]],
    original=before[[values]],continuous=after[[values]],lo_before=before$lo,lo_after=after$lo,
    hi_before=before$hi,hi_after=after$hi,changed_decision=(before$lo>1 | before$hi<1)!=(after$lo>1 | after$hi<1))
  if (name=="ring1b_pairs") {
    stopifnot(identical(before$state,after$state),max(abs(after$lo[changed]-whole$lo[1:4]))<1e-12,
              max(abs(after$hi[changed]-whole$hi[1:4]))<1e-12)
  }
  if (name=="ring1b_pooled") {
    mh <- data.frame(table="stratified",group=before$set,original=before$mh_pairs_or,continuous=after$mh_pairs_or,
         lo_before=before$mh_lo,lo_after=after$mh_lo,hi_before=before$mh_hi,hi_after=after$mh_hi,
         changed_decision=(before$mh_lo>1 | before$mh_hi<1)!=(after$mh_lo>1 | after$mh_hi<1))
    results$mh <- mh[changed,]
  }
  results[[name]] <- current[changed,]
}
changes <- do.call(rbind,results)
print(changes)
write_precise(changes,"verification/rna/63k2.tsv")
