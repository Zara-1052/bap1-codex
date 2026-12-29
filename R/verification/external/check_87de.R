# Rscript verification/external/check_87de.R
# Tree values must be identical. Allow 1e-9 point error for ridge
# linear algebra, 1e-10 on gains and 1e-8 plus 1e-11 relative on
# individual chromosome sums. Preserve the original screen and wins.
suppressPackageStartupMessages(library(dplyr))
source("verification/external/activity_compare.R")
tests <- list()
present <- read_parquet(file.path(original,"transfer_predictions.parquet"))
n <- 0
for (method in c("tree","ridge")) for (endpoint in unique(present$target)) {
  stem <- paste(method,endpoint,sep="_")
  y <- readRDS(file.path(transfer_fits,paste0(stem,".rds")))
  z <- read_parquet(file.path(earlier,paste0(stem,".parquet")))
  combined <- present[present$method==method & present$target==endpoint,names(y)]
  values <- setdiff(names(y),c("ref","chr_n","truth"))
  stopifnot(length(values)==24L,!anyDuplicated(y$ref))
  numbers <- if (method=="tree") character() else values
  tests[[stem]] <- compare_tables(y,z,stem,NULL,numbers,1e-9)
  tests[[paste0(stem,"_full")]] <- compare_tables(y,combined,paste(stem,"joined"),NULL,numbers,1e-9)
  n <- n+nrow(y)*length(values)
}
cat(n,"individual predictions\n")
key <- c("method","target","model","block","position")
scores <- activity_result("transfer_scores.tsv")
source <- read_tsv(file.path(original,"transfer_scores.tsv"))
tests$scores <- compare_tables(scores,source,"transfer scores",key,
                               c("before","after","delta","genome_lo","genome_hi"),1e-10)
decisions <- function(x) data.frame(x[key],direction=sign(x$delta),lo=sign(x$genome_lo),hi=sign(x$genome_hi))
tests$limits <- compare_tables(decisions(scores),decisions(source),"signs and limits",key)
err <- activity_result("transfer_errors.tsv.gz")
prior <- read_tsv(file.path(original,"transfer_errors.tsv.gz"))
tests$errors <- compare_tables(err,prior,"chromosome loss",c(key,"chr_n"),
                               c("sst","sse_low","sse_high"),1e-8,1e-11)
wins <- function(x) data.frame(x[c(key,"chr_n")],smaller=x$sse_high<x$sse_low)
tests$wins <- compare_tables(wins(err),wins(prior),"wins",c(key,"chr_n"))
# The synthesis supporting() check aggregates the 19 losses separately.
block <- err %>% group_by(across(all_of(key))) %>%
         summarise(delta=(sum(sse_low)-sum(sse_high))/sum(sst),.groups="drop")
stopifnot(nrow(block)==300L)
tests$synthesis <- compare_tables(block,source[c(key,"delta")],"synthesis",key,"delta",1e-8)
varied <- activity_result("transfer_precision.tsv")
print(colSums(varied[c("sign_change","interval_change")]))
cat("Largest shift from double denominator",max(abs(varied$shift)),"\n")
save_comparison(do.call(rbind,tests),"verification/external/87de.tsv")
