# 57_alternatives/section_57x10a_failed_ratio.R
# Historical calculation only. Why was the optimized corrected ratio abandoned?
# Unit: one paired response and one omitted chromosome.
# Inputs: 57x10 first, corrected and uncorrected second moments in original order.
# Outputs: 57_alternatives/historical/attempted_ratios.tsv and failed_ratio.tsv.
# Working directory: research/R
# Rscript 57_alternatives/section_57x10a_failed_ratio.R

source("57_alternatives/sparse_change.R")
directory <- "57_alternatives/historical"
dir.create(directory,showWarnings=FALSE)
results <- readRDS(file.path(review_folder,"sparse_omissions.rds"))
labels <- read.delim(file.path(review_folder,"sparse_screens.tsv.gz"))
keys <- c("minimum","selection","comparison","endpoint","pair","screen")
attempts <- list()
# The original checked every deletion before computing the ratios on
# a given selection. End that attempt at the first rejected selection.
for (i in seq_along(results)) {
  x <- results[[i]]
  allowed <- x[,"second"]>x[,"first"]^2 & x[,"raw_second"]>=x[,"second"]
  estimate <- data.frame(labels[rep(i,20),keys],omit=0:19,
     x[,c("first","second","raw_second","signed_variance")],allowed,row.names=NULL)
  if (!all(allowed)) {
    failed <- estimate
    print(failed[!allowed,])
    write_precise(failed,file.path(directory,"failed_ratio.tsv"))
    break
  }
  estimate$optimized_lower <- pmin(0,estimate$first)^2/estimate$second
  attempts[[i]] <- estimate
}
write_precise(do.call(rbind,attempts),file.path(directory,"attempted_ratios.tsv"))
cat(length(attempts),"selections completed before the variance check stopped this calculation in",directory,"\n")
