# Rscript verification/external/check_59dn1719.R
source("59_cerebellar_dnmt/filter_effects.R")
source("verification/external/cerebellar_checks.R")
checks <- list()
checks$grid <- compare_tables(read_tsv(file.path(dnmt_raw,"grid_counts.tsv")),
            read_tsv(file.path(cerebellar_reference,"eligible.tsv")),"full exact grid",c("group","screen"))
# The five calls in saved read examples are real. Count their
# agreement independently by matching directly to the 56ga02 arrays.
sample <- gabel_calls(gabel_ids[1])
calls <- read_tsv(file.path(dnmt_raw,"logged_calls.tsv"))
stopifnot(all(calls$chrom=="chr6"),all(calls$run=="SRR1930024"))
rows <- match(calls$pos,read_words("chr6")$pos)
stopifnot(!anyNA(rows),all(sample$chr6[cbind(rows,1L+calls$strand,1L)]==calls$m),
             all(sample$chr6[cbind(rows,1L+calls$strand,2L)]==1))
check <- read_tsv(file.path(dnmt_raw,"logged_overlap.tsv"))
stopifnot(all(aggregate(agree~filter,check,sum)$agree==nrow(calls)))
# In the absent-reads branch these two fields are derived from
# supplied counts, so require the original numerator and denominator
# individually, then require a result accurate to 1e-12 points.
checks$bounds <- dnmt_file("filter_impact",NULL,c("filter","group","screen","sample"),
                         "bound_pp",1e-12,folder=dnmt_raw)
checks$overlap <- dnmt_file("release_overlap",NULL,c("filter","sample"),"agreement",1e-12,folder=dnmt_raw)
raw <- read_tsv(file.path(cerebellar_reference,"raw_effects.tsv.gz"))
keys <- c("filter","mode","group","metric","sample")
reported <- subset(raw,sample %in% c("control","deletion","difference"))
derived <- read_tsv(file.path(dnmt_raw,"derived_contrasts.tsv"))
# Reconstruct differences of averages of four reported numbers, each
# rounded to ten significant digits on the 0-100 scale. A four-term
# contrast followed by subtraction of a reference contrast can lose
# up to 2.5e-8 points. No equivalent reconstruction of the SE is implied.
checks$point <- compare_tables(derived,reported[names(derived)],"raw point combinations",
                              keys,"value",2.5e-8)
tag <- function(d) do.call(paste,d[keys])
r <- reported$value[match(tag(derived),tag(reported))]
stopifnot(!anyNA(r),all(sign(derived$value)==sign(r)))
before <- read_tsv(file.path(dnmt_raw,"retained_by_rule.tsv"))
comparison <- read_tsv(file.path(cerebellar_reference,"raw_qc.tsv"))
for (i in seq_len(nrow(before))) {
  d <- before[i,]
  eligible <- comparison$run==d$run & comparison$filter<cutoffs[d$filter]
  cols <- c("fragments","cg","mcg","ch","mch")
  stopifnot(all(unlist(d[cols],use.names=FALSE)==colSums(comparison[eligible,cols])))
}
cat(nrow(derived),"paired summary contrasts. Per-call effects and intervals require original reads or CG records.\n")
save_comparison(do.call(rbind,checks),"verification/external/59dn1719.tsv")
