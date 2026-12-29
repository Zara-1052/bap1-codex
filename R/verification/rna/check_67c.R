# From research/R   Rscript verification/rna/check_67c.R
source("verification/rna/snp_checks.R")
initial <- read67("flox_cre_atac.tsv")
new <- read67("cre_recount.tsv")
old <- read67("cre_recount.tsv",review67)
hits <- read67("cre_hits.tsv")
checks <- list(release67("flox_cre_atac.tsv",initial),
               compare_sheet(new[names(old)],old,"independent Cre",key="lib"),
               release67("cre_recount_normalised.tsv",new,review67,"lib",5L))
rates <- read67("cre_normalization.tsv")
text <- with(rates,sprintf("%s: ATACmut1 %.3f; ATACmut2-6 median %.3f range %.3f-%.3f; ratio to median %.3f",
                          measure,mut1,ref_median,low,high,relative))
log <- readLines(file.path(audit,"verify/logs/cre_recount_summary.log"))
stopifnot(identical(text,grep("^per_",log,value=TRUE)))
for (id in initial$lib) {
  d <- hits[hits$lib==id,]
  x <- initial[initial$lib==id,]
  y <- new[new$lib==id,]
  stopifnot(sum(d$unplaced & d$sparse)==x$cre_reads,
            sum(d$unplaced & d$loxp & d$bap1)==x$loxp_reads_with_bap1_flank,
            sum(d$unmapped & d$dense)==y$cre_unmapped,
            sum(!d$unmapped & d$dense)==y$cre_mapped_control)
}
print(colSums(new[c("unmapped_records","cre_unmapped","cre_mapped_control")]))
write_checks(do.call(rbind,checks),"verification/rna/67c.tsv")
