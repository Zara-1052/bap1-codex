# From research/R with the original R_env.
# Set ATAC_REFERENCE to fullpeak, summit, de_dates, de_extra,
# de_drop_ctrl6, v6_de, v8_de_fitted, v13_de_asrun or v17_doubled.
# Rscript verification/rna/replay_64_models.R
# Isolate every historical program and intercept its result objects
# before rounding. Only input matrices and sample information are supplied.
suppressPackageStartupMessages({library(data.table);library(DESeq2);library(edgeR)})
data.table::setDTthreads(1L)
choice <- Sys.getenv("ATAC_REFERENCE","fullpeak")
source <- "../reviews/opus_audit/atac_counts"
# A separate check can replace the geometric denominator with the
# arithmetic mean. Preserve all other source calculations and run
# that sensitivity in its own location.
sensitivity <- Sys.getenv("ATAC_REPLAY_MEAN","geometric")
stopifnot(sensitivity %in% c("geometric","arithmetic"))
correct <- sensitivity=="arithmetic"
base <- Sys.getenv("ATAC_RUN",if (correct) "64_arithmetic" else "64_models")
target <- file.path("verification/rna/iterations",base,choice)
audit <- !startsWith(choice,"v")
program <- if (choice %in% c("fullpeak","summit")) "de" else choice
path <- file.path(if (audit) source else file.path(source,"verify"),"code",paste0(program,".R"))
if (!file.exists(path) || dir.exists(target)) stop("Check original source and fresh target for ",choice)
result <- file.path(target,"results")
dir.create(result,recursive=TRUE)
prefix <- if (audit) source else file.path(source,"verify")
inputs <- if (audit) c("counts_fullpeak_q15.tsv.gz","counts_summit_q15.tsv.gz","counts_bins10k_q15.tsv.gz",
                       "universe_fullpeak_autosomal.tsv.gz","universe_summit_autosomal.tsv.gz",
                       "library_stats.tsv","libsizes.tsv",if (choice=="de_dates" && !correct) "de_calls_fullpeak.tsv.gz") else
  c("fc_reads.txt.gz","fc_frags.txt.gz","idxstats_mapped.tsv",if (choice=="v8_de_fitted") "v7_fitted_sizefactors.tsv")
stopifnot(all(file.copy(file.path(prefix,"results",inputs),result)))
code <- readLines(path)
if (correct) {
  j <- which(startsWith(code,"gm <- function(x) x / exp(mean(log(x)))"))
  stopifnot(audit,length(j)==1L,base!="64_models")
  code[j] <- "gm <- function(x) x / mean(x)"
  if (choice=="de_dates") {
    updated <- file.path(dirname(target),"fullpeak/results/de_calls_fullpeak.tsv.gz")
    stopifnot(file.copy(updated,result))
  }
  cat("Sensitivity only. Replaced the divisor in line",j,"with mean(x).\n")
}
code[startsWith(code,"R <- normalizePath(")] <- "R <- destination"
code[startsWith(code,'V <- "/data2/codex/research')] <- "V <- local_dir"
code[startsWith(code,'S <- "/data2/codex/work/scratch')] <- "S <- destination"
code[startsWith(code,"args <- commandArgs(")] <- "U <- universe"
if (choice=="v6_de") {
  code <- sub('fc_reads.txt"','fc_reads.txt.gz"',code,fixed=TRUE)
  code <- sub('fc_frags.txt"','fc_frags.txt.gz"',code,fixed=TRUE)
}
stopifnot(!any(grepl("^R <- normalizePath|^V <- .*/reviews/|^S <- .*/scratch/",code)))
# Do not intercept any calculation. Save the full native estimate
# returned by the corresponding library for each historical call.
env <- new.env(parent=globalenv())
env$destination <- result
env$local_dir <- target
env$universe <- choice
n <- 0L
record <- function(object) {
  n <<- n+1L
  file <- file.path(target,sprintf("fit_%02d.rds",n))
  saveRDS(object,file)
  cat(format(Sys.time(),tz="UTC"),"captured",file,"\n")
}
env$results <- function(object,...) {
  fit <- DESeq2::results(object,...)
  record(list(engine="DESeq2",values=as.data.frame(fit),factors=sizeFactors(object),
              dispersion=dispersions(object),rows=rownames(object),
              design=model.matrix(design(object),data=as.data.frame(colData(object))),
              threshold=metadata(fit)$filterThreshold))
  fit
}
env$topTags <- function(object,...) {
  fit <- edgeR::topTags(object,...)
  record(list(engine="edgeR",values=fit$table,factors=object$samples,
              dispersion=object$dispersion,rows=rownames(object),design=object$design))
  fit
}
cat("Replaying",path,"under",target,"\n")
eval(parse(text=code),envir=env)
cat("Captured",n,"complete result tables.\n")
print(sessionInfo())
