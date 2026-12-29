# 29_k36/section_29k11_unit_correlations.R
# How much does a correlation depend on gene eligibility and the unit of observation?
# Unit    two finite measurements at a gene, a K36me2 nomination, or a K36me3 nomination
# Inputs  29k10 coding-gene panels with eligibility and direct signals
# Outputs 29_k36/tables/legacy/ gene_units_* correlations, chromosome jackknife limits and individual traces
# From research/R in mariner_env run
# Rscript 29_k36/section_29k11_unit_correlations.R

library(data.table)
setDTthreads(1L)
source("29_reference/reference_alignment.R")
out <- "29_k36/tables/legacy"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
variables <- c("k36me2_d","k36me3_d","ub_d","ac_d","me3_d","atac_d","RNA","mc_d","hmc_d","sum_d","share_d")
all_pairs <- rbind(t(combn(variables,2)),matrix(c(
   "k36me2_ratio","k36me3_ratio","k36me2_rank","k36me3_rank","k36me2_all_d","k36me3_d",
   "k36me2_d","workbook_RNA","k36me3_d","workbook_RNA","workbook_RNA","RNA",
   "mc_diff","mc_d","hmc_diff","hmc_d","k36me2_d","mc_diff","k36me2_d","hmc_diff"),ncol=2L,byrow=TRUE))
historical_pairs <- matrix(c(
   "me2_fold","me3_fold","me2_fold","mc_diff","me2_fold","hmc_diff","me2_fold","k27me3_fold",
   "me2_fold","k36me2_d","me3_fold","k36me3_d","me2_fold","site2_k36me2_all_d","me3_fold","site3_k36me3_d",
   "site2_k36me2_d","site3_k36me3_d","site2_k36me2_d","site2_k36me3_d","site3_k36me2_d","site3_k36me3_d",
   "site2_k36me2_d","site2_me3_d","site3_k36me2_d","site3_me3_d","site2_k36me2_d","site2_mc_d",
   "site2_k36me2_d","site2_hmc_d","site2_k36me2_d","site2_sum_d","me2_fold","RNA","me3_fold","RNA"),
   ncol=2L,byrow=TRUE)

# 29k11.1  Compare the same pair of marks in different places ----
# The first pair uses the two previously nominated positions. The
# second and third use a common interval defined by me2 or me3.
# Keep the reported historical omission of jackknife intervals in
# the low, intermediate and more restricted old-both groups.
correlate_genes <- function(key,d,groups) {
  selected <- d[groups[[key]]]
  pairs <- if (startsWith(key,"old")) rbind(all_pairs,historical_pairs) else all_pairs
  jackknife <- !grepl("^(low|inter|old_both_)",key)
  rows <- lapply(seq_len(nrow(pairs)),function(i) {
    left <- pairs[i,1L]
    right <- pairs[i,2L]
    x <- selected[[left]]
    y <- selected[[right]]
    keep <- is.finite(x) & is.finite(y)
    comparison <- rank_interval(x[keep],y[keep],selected$chrom[keep],jackknife)
    cbind(data.table(subset=key,x=left,y=right),comparison)
  })
  cat(key,nrow(selected),"genes examined in",nrow(pairs),"comparisons\n")
  rbindlist(rows)
}
for (scope in c("training","holdout","all")) {
  data <- readRDS(file.path(out,paste0("gene_units_",scope,".rds")))
  d <- data$genes
  results <- parallel::mclapply(names(data$groups),correlate_genes,d=d,groups=data$groups,
                                  mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(!vapply(results,is.data.frame,TRUE))
  if (length(bad)) stop(names(data$groups)[bad[1]]," ",results[[bad[1]]])
  comparisons <- rbindlist(results)
  print(comparisons[subset=="old_both" & ((x=="me2_fold" & y=="me3_fold") |
         (grepl("^site",x) & grepl("k36me3_d",y)))])
  write_precise(comparisons,file.path(out,paste0("gene_units_",scope,".tsv")))
  write_precise(d,file.path(out,paste0("gene_units_",scope,"_trace.tsv.gz")))
}
cat("Saved within-site and between-site association tests under",out,"\n")
