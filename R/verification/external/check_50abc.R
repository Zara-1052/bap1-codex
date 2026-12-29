# Rscript verification/external/check_50abc.R
# Files, hashes, flags, integer counts, positions, junctions and hashes
# agree exactly. Direct doubles, scipy linregress and deltas have a
# 1e-12 absolute tolerance for summation and covariance normalization.
source("verification/core/compare.R")
tables <- "50_assay_controls/tables"
ref <- "../investigations/assay_qc"
checks <- list()
for (file in c("inputs.tsv","puc19_cg.tsv.gz","puc19_reads.tsv.gz","junction_reads.tsv","clip_hashes.tsv",
               "puc19_samples.tsv","regression.tsv")) {
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  continuous <- switch(file,"puc19_samples.tsv"=grep("pct$",names(x),value=TRUE),
                       "regression.tsv"=names(x)[5:ncol(x)],character())
  checks[[file]] <- compare_tables(x,y,file,numeric_fields=continuous,atol=1e-12)
}
x <- read_tsv(file.path(tables,"recounted_cg.tsv.gz"))
y <- read_tsv(file.path(ref,"puc19_cg.tsv.gz"))
checks$bam <- compare_tables(x,y,"direct_BAM_counts",c("sample_id","release","puc19_pos0"))
save_comparison(do.call(rbind,checks),"verification/external/50abc.tsv")
