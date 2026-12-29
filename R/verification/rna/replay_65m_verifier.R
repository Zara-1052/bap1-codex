# From research/R in mariner_env   Rscript verification/rna/replay_65m_verifier.R
# Intercept the independent v4–8 fits, preserving original sample order.
# Record the complete state needed for coefficient and uncertainty checks.
suppressPackageStartupMessages({library(limma);library(edgeR)})
origin <- normalizePath("../reviews/opus_audit/meth_result4/verify")
replay <- normalizePath(Sys.getenv("METH4_REPLAY","verification/rna/iterations/65_context"))
directory <- file.path(replay,"verify")
stopifnot(dir.create(directory,recursive=TRUE,showWarnings=FALSE))
runs <- c("v4","v4b","v7","v8","v8b","v8c","v8d","v8e","classified")
for (tag in runs) {
  script <- Sys.glob(file.path(origin,"code",paste0(if(tag=="classified") "v8e" else tag,"_*.R")))
  stopifnot(length(script)==1L)
  output <- file.path(directory,tag)
  stopifnot(dir.create(output))
  raw <- file.path(replay,if(tag=="classified") "v5_classified" else "v5")
  code <- readLines(script)
  code <- gsub("/data2/codex/work/scratch/opus_audit/meth_result4_verify",raw,code,fixed=TRUE)
  code <- gsub("/data2/codex/research/reviews/opus_audit/meth_result4/verify/results",output,code,fixed=TRUE)
  writes <- grep("write[.]table",code,value=TRUE)
  if (length(writes)) stopifnot(all(grepl("file.path(OUT,",writes,fixed=TRUE)),
                                 any(grepl(output,code,fixed=TRUE)))
  cat(tag,script,digest::digest(file=script,algo="sha256"),"\n")
  scope <- new.env(parent=globalenv())
  count <- 0L
  intercept <- function(data) {
    count <<- count+1L
    saveRDS(data,file.path(output,sprintf("fit_%03d.rds",count)))
  }
  scope$eBayes <- function(fit,...) {
    value <- limma::eBayes(fit,...)
    # Keep every tested p-value. No unneeded fitted matrices retained.
    intercept(list(method="limma",design=value$design,beta=value$coefficients,
                   p=value$p.value,df=value$df.total,s2post=value$s2.post,trend=list(...)$trend))
    value
  }
  scope$glmQLFTest <- function(fit,...) {
    value <- edgeR::glmQLFTest(fit,...)
    intercept(list(method="edgeR",design=fit$design,beta=value$table$logFC,
      p=value$table$PValue,prior=fit$df.prior,offset=fit$offset,dispersion=fit$dispersion))
    value
  }
  eval(parse(text=code),envir=scope)
  for (path in list.files(output,pattern="[.]tsv$",full.names=TRUE)) {
    if (tag=="classified") next
    original <- file.path(origin,"results",basename(path))
    stopifnot(identical(readLines(path),readLines(original)))
  }
  cat(tag,count,"fits complete\n")
}
