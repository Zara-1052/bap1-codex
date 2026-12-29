# From research/R   Rscript verification/rna/check_65ga08.R
source("verification/rna/gst_checks.R")
source("65_gst_runs/fragment_sets.R")
checks <- list()
checks$peak <- check_gst(old_scale,"peak_windows.tsv.gz",gst_region("feb"))
checks$runs <- check_gst(old_young,"archived_runs.tsv",read_gst("archived_runs.tsv",young_tables),verify=TRUE)
checks$bap1 <- check_gst(old_young,"bap1_core.tsv",read_gst("bap1_midpoints.tsv"),"track")
for (set in c("adult","p13","p12","union")) {
  x <- gst_region(set)
  checks[[set]] <- check_gst(old_young,paste0("regions_",set,".tsv.gz"),x)
}
for (set in c("feb","genes")) {
  x <- gst_region(set)
  x$Name <- x$gene
  ref <- read4(paste0(set,".tsv.gz"),gst_replay)
  checks[[paste(set,"key")]] <- compare_sheet(x[names(ref)],ref,paste(set,"positions"))
}
finish_gst(checks,"a08")
source <- read4("matrices.tsv",gst_replay)
all_counts <- list()
for (version in unique(paste(source$set,source$rule))) {
  label <- strsplit(version," ")[[1]]
  m <- gst_counts(label[1],label[2])
  expected <- source[source$set==label[1] & source$rule==label[2],]
  stopifnot(identical(colnames(m),expected$track))
  out <- data.frame(set=label[1],rule=label[2],track=expected$track,n=nrow(m),sum=colSums(m),
         reference_sum=expected$sum,sha256=apply(m,2,integer_hash),reference_hash=expected$sha256)
  out$pass <- out$sum==out$reference_sum & out$sha256==out$reference_hash & out$n==expected$n
  all_counts[[version]] <- out
}
records <- do.call(rbind,all_counts)
write_precise(records,file.path(gst_checks,"65ga08_matrices.tsv"))
print(table(records$set,records$pass))
if (any(!records$pass)) {print(head(subset(records,!pass)));stop("Count discrepancy")}
cat("All",sum(records$n),"fragment counts match the recreated HDF5 comparisons\n")
