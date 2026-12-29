# Rscript verification/rna/replay_65_cross_models.R in R_env, after replay_65_cross_shares.py.
# Set HISTONE_TEST to q15, q0, quiet, alternative, review, or review_filtered.
suppressPackageStartupMessages({library(DESeq2);library(edgeR);library(data.table)})
data.table::setDTthreads(1L)
study <- "../reviews/opus_audit/crossmark_diffbind"
root <- "verification/rna/iterations/65_cross"
inputs_root <- file.path(root,Sys.getenv("HISTONE_MODEL_INPUTS","."))
branch <- Sys.getenv("HISTONE_TEST","q15")
programs <- c(q15="factorial",q0="factorial",quiet="quiet_arm",alternative="deseq_alt",
              review="deseq_refs",review_filtered="deseq_refs")
program <- programs[[branch]]
stopifnot(!is.null(program))
review <- startsWith(branch,"review")
destination <- file.path(root,Sys.getenv("HISTONE_REPLAY","models"),branch)
if (dir.exists(destination)) stop("Fresh destination required for ",branch)
dir.create(file.path(destination,"results"),recursive=TRUE)
path <- file.path(if (review) file.path(study,"verify") else study,"code",paste0(program,".R"))
text <- readLines(path)
if (review) {
  text <- sub("args <- commandArgs(TRUE)","args <- supplied",text,fixed=TRUE)
  args <- c(file.path(inputs_root,"review"),file.path(destination,"results"),
           if (branch=="review_filtered") "indepfilter")
} else {
  inputs <- c("library_sizes.tsv","counts_inK27ac.tsv.gz","counts_inK27me3.tsv.gz",
              if (program!="factorial") "class_shares_libraries.tsv")
  stopifnot(all(file.copy(file.path(inputs_root,"audit/results",inputs),file.path(destination,"results"))))
  args <- c(destination,branch)
  text[startsWith(text,"args <- commandArgs")] <- "args <- supplied"
  text[startsWith(text,"here <-")] <- "here <- supplied[1L]"
  text[startsWith(text,"scratch <-")] <- "scratch <- bin_dir"
}
stopifnot(!any(grepl("/data2/codex/research/reviews|/data2/codex/work/scratch|commandArgs",text,fixed=FALSE)))
env <- new.env(parent=globalenv())
env$supplied <- args
env$bin_dir <- file.path(inputs_root,"audit/scratch")
i <- 0L
record <- function(object) {
  i <<- i+1L
  file <- file.path(destination,sprintf("fit_%03d.rds",i))
  saveRDS(object,file)
  cat(format(Sys.time(),tz="UTC"),program,file,nrow(object$values),"rows\n")
}
env$results <- function(object,...) {
  value <- DESeq2::results(object,...)
  record(list(engine="DESeq2",counts=DESeq2::counts(object),values=as.data.frame(value),
     design=model.matrix(DESeq2::design(object),as.data.frame(SummarizedExperiment::colData(object))),
     size=DESeq2::sizeFactors(object),dispersion=DESeq2::dispersions(object),
     threshold=S4Vectors::metadata(value)$filterThreshold))
  value
}
env$topTags <- function(object,...) {
  value <- edgeR::topTags(object,...)
  record(list(engine="edgeR",counts=object$counts,values=value$table,
       design=object$design,size=object$samples,dispersion=object$dispersion))
  value
}
cat("Original program",path,"inputs",paste(args,collapse=", "),"\n")
eval(parse(text=text),envir=env)
stopifnot(i==switch(program,factorial=46L,deseq_alt=24L,quiet_arm=12L,deseq_refs=32L))
cat(i,"unrounded fits saved.\n")
print(sessionInfo())
