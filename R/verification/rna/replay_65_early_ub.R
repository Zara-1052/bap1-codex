# Rscript verification/rna/replay_65_early_ub.R from research/R in diffbind
# Fit the historical counting-unit audit from the newly recreated
# 65a full counts. The two earlier attempts survive only as log lines.
suppressPackageStartupMessages({library(DiffBind);library(DESeq2);library(BiocParallel)})
register(SerialParam())
folder <- "65_histones/01_runs/early_ub"
study <- "../reviews/opus_audit/diffbind_runs/code"
name <- Sys.getenv("P12_CHECK","mate_counting_test")
stopifnot(name %in% c("mate_counting_test","pca_all_vs_db"))
path <- file.path(study,paste0(name,".R"))
out <- file.path("verification/rna/iterations/65_early_ub",name)
if (dir.exists(out)) stop("Fresh destination required at ",out)
dir.create(out,recursive=TRUE)
text <- readLines(path)
text[startsWith(text,"args <- commandArgs")] <- "args <- c(input_file,destination)"
stopifnot(!any(grepl("/data2/.*/scratch|^args <- commandArgs",text)))
env <- new.env(parent=globalenv())
env$input_file <- file.path(folder,"full.rds")
env$destination <- out
idx <- 0L
env$results <- function(object,...) {
  idx <<- idx+1L
  x <- DESeq2::results(object,...)
  saveRDS(list(values=as.data.frame(x),counts=DESeq2::counts(object),
     factors=DESeq2::sizeFactors(object),dispersion=DESeq2::dispersions(object),
     design=model.matrix(design(object),data=as.data.frame(colData(object)))),
     file.path(out,paste0("fit_",idx,".rds")))
  x
}
eval(parse(text=text),envir=env)
if (name=="mate_counting_test") stopifnot(idx==4L)
print(sessionInfo())
