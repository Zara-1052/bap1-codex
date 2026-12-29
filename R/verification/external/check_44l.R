# Rscript verification/external/check_44l.R
# Direct comparison in stored order, since 45u takes this order forward.
# Ratios and logarithms within 2e-13 absolute, directions and calls exact.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "44_valleys/tables"
original <- "../investigations/valleys/results"
peaks <- readRDS(file.path(tables,"chromatin_per_peak.rds"))
old <- read_parquet(file.path(original,"chromatin_per_peak.parquet"))
fields <- grep("^(q30|unique)_",names(peaks),value=TRUE)
ev <- list(peaks=compare_tables(peaks,old,"peaks",numeric_fields=fields,atol=2e-13))
signed <- function(x) as.data.frame(lapply(x[c("DNA",fields)],sign))
ev$direction <- compare_tables(signed(peaks),signed(old),"direction")
for (tag in c("k4_atac","concordance")) {
  file <- paste0(tag,".tsv")
  keys <- c("group","early","late","filter","width","kind",if (tag=="k4_atac") "stat" else "rule")
  ev[[tag]] <- compare_tables(file.path(tables,file),file.path(original,file),tag,keys)
}
save_comparison(do.call(rbind,ev),"verification/external/44l.tsv")
