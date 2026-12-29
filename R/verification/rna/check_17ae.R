# From research/R run   Rscript verification/rna/check_17ae.R
source("verification/rna/check_table.R")
out <- "17_introns/tables"
ref <- "../investigations/long_genes/results"
files <- c("intron_regions.tsv.gz","intron_sense.tsv.gz","intron_opposite.tsv.gz",
           "intron_sense_qc.tsv","intron_opposite_qc.tsv","intron_check.tsv.gz",
           "intron_pairs_check.tsv.gz","intron_full_overlap_filter.tsv",
           paste0("intron_pairs_",c("sense","opposite","no_clip_or_insertion","overlap"),".tsv.gz"))
checks <- lapply(files,function(file) {
  cat(file,"\n")
  compare_sheet(file.path(out,file),file.path(ref,file),file,atol = 0,rtol = 0)
})
for (file in c("intron_bam.tsv","intron_pairs_depth.tsv")) {
  x <- read_check(file.path(out,file))
  y <- read_check(file.path(ref,file))
  checks[[length(checks)+1L]] <- compare_sheet(x,y[names(x)],file,key = "sample",atol = 0,rtol = 0)
}
# Compare all query names in the featureCounts CORE retention test. The
# original work/scratch file is used only as an additional verification input.
audit <- read.delim(file.path(out,"intron_full_overlap_pairs.tsv.gz"))
previous <- read.delim("/data2/codex/work/scratch/long_genes/overlap_check/selected.bam.featureCounts",
   header = FALSE,col.names = c("key","reason","count","assigned_to"))
checks[[length(checks)+1L]] <- compare_sheet(audit[names(previous)],previous,"featureCounts_CORE",
                                             key = "key",atol = 0,rtol = 0)
write_checks(do.call(rbind,checks),"verification/rna/17ae.tsv")
