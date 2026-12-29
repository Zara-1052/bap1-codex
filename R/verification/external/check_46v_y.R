# Rscript verification/external/check_46v_y.R
# Require exact selection sizes, folds, labels, directions and interval calls.
# Linear fits allow up to 1e-8 points for independent Cholesky and QR
# implementations. Tree outputs allow 1e-10 absolute apart from printed
# precision. A changed split in a fitted tree is not a rounding error.
source("shared/formats.R")
source("verification/core/compare.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
ref <- "../investigations/ring_dna/results"
work <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/ring_dna")
data.table::setDTthreads(1L)
keys <- c("panel","stage","source","select","evaluate","model")
ev <- list()
for (method in c("linear","tree")) {
  members <- readRDS(file.path(tables,paste0(method,"_members.rds")))
  stopifnot(all(lengths(members$index)==members$jobs$n))
  for (type in c("slopes","scores")) {
    file <- paste0("continuous_",method,"_",type,".tsv.gz")
    x <- read_tsv(file.path(tables,file))
    y <- read_tsv(file.path(ref,file))
    id <- if (type=="slopes") c(keys,"outcome","covariate") else keys
    decimal <- setdiff(names(y),c(id,"n","source_n","U","R","predictors"))
    for (field in intersect(decimal,c("b","lo","hi","gain_R","gain_U"))) {
      x[[paste0(field,"_sign")]] <- sign(x[[field]])
      y[[paste0(field,"_sign")]] <- sign(y[[field]])
    }
    stopifnot(!anyDuplicated(x[id]),!anyDuplicated(y[id]))
    ev[[file]] <- compare_tables(x,y,file,id,decimal,atol=if (method=="linear") 1e-8 else 1e-10,rtol=5.1e-10)
  }
}
x <- readRDS(file.path(tables,"tree_residual.rds"))
y <- read_parquet(file.path(work,"tree_residual.parquet"))
id <- c("chrom","row","center","panel","stage","source","select","evaluate")
stopifnot(!anyDuplicated(x[id]),!anyDuplicated(y[id]))
ev$residuals <- compare_tables(x,y,"residuals",id,setdiff(names(y),c(id,"fold")),atol=1e-10)
for (tag in c("calibration_splits","calibration")) {
  file <- paste0(tag,".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  id <- c("panel","stage","item",if (tag=="calibration_splits") "evaluate")
  decimal <- setdiff(names(y),c(id,paste0("n",1:4)))
  for (field in decimal) {
    x[[paste0(field,"_sign")]] <- sign(x[[field]])
    y[[paste0(field,"_sign")]] <- sign(y[[field]])
  }
  ev[[tag]] <- compare_tables(x,y,tag,id,decimal,atol=1e-10,
                              rtol=if (tag=="calibration_splits") 5.01e-9 else 5.1e-10)
}
save_comparison(do.call(rbind,ev),"verification/external/46v_y.tsv")
