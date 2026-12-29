# Compare the entire outcome and chromosome-loss tables. Allow
# 5e-10 for ridge or tree Q², 2e-9 + 1e-11 relative for individual
# chromosome sums of squared errors. Check actual decisions exactly.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/retained_file.R")
source("shared/precision.R")
check_scores <- function(label,analysis) {
  original <- "../investigations/discordance/results"
  root <- "80_discordance/tables"
  key <- c("mode","cohort","outcome","comparison","method")
  result <- list()
  summary <- paste0(label,"_results.tsv")
  a <- read_tsv(file.path(root,summary))
  b <- read_tsv(file.path(original,summary))
  result$estimates <- compare_tables(a,b,label,key,c("before","after","delta","genome_lo","genome_hi"),5e-10)
  decisions <- function(x) data.frame(x[key],direction=sign(x$delta),
                  positive=x$genome_lo>0,negative=x$genome_hi<0)
  result$interval <- compare_tables(decisions(a),decisions(b),paste(label,"decisions"),key)
  x <- read_tsv(file.path(root,paste0(label,"_blocks.tsv.gz")))
  y <- read_parquet(file.path(original,paste0(label,"_blocks.parquet")))
  columns <- c("with_sse","without_sse","sst")
  keys <- c(key,"chrom")
  stopifnot(!anyDuplicated(x[keys]),!anyDuplicated(y[keys]))
  result$loss <- compare_tables(x,y,paste(label,"chromosome loss"),keys,columns,2e-9,1e-11)
  gains <- function(d) data.frame(d[keys],better=d$without_sse>d$with_sse)
  result$wins <- compare_tables(gains(x),gains(y),paste(label,"wins"),keys)
  save_comparison(do.call(rbind,result),paste0("verification/external/",analysis,".tsv"))
}
