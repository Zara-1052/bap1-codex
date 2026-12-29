# From research/R in diffbind   Rscript verification/rna/replay_65gc_age.R
# Recover the absent per-site fits in memory. The original
# age_run.R and v_age_contrasts.R summaries were verified beforehand.
# Use the reconstructed integer matrices and original sample table.
suppressPackageStartupMessages(library(DESeq2))
source("verification/rna/gst_checks.R")
selected <- strsplit(Sys.getenv("GST_GENOTYPE","ctrl,mut"),",",fixed=TRUE)[[1]]
for (genotype in selected) {
  tests <- inputs <- list()
  folder <- file.path(run_tables,"age_models",genotype)
  recover <- read_gst(paste0("raw_age",genotype,".rds"))
  verify_fit <- function(r,dds) {
    id <- fit_names[length(tests)+1L]
    current <- read_gst(paste0(id,".rds"),folder)
    reference <- as.data.frame(r)
    reference$dispersion <- DESeq2::dispersions(dds)
    reference$call <- ifelse(!is.na(r$padj) & r$padj<.05,sign(r$log2FoldChange),0)
    tests[[id]] <<- compare_sheet(current$counts,reference,paste(genotype,id),atol=0,rtol=0)
    data <- as.data.frame(SummarizedExperiment::colData(dds))
    matrix <- model.matrix(design(dds),data)
    inputs[[id]] <<- rbind(part4(paste(id,"samples"),rownames(current$design),colnames(dds)),
       part4(paste(id,"factors"),current$factors,DESeq2::sizeFactors(dds)),
       part4(paste(id,"design"),current$design,matrix))
    cat(genotype,id,"checked",nrow(reference),"sites with",sum(!tests[[id]]$pass),"nonidentical columns\n")
    print(tests[[id]][!tests[[id]]$pass,])
    invisible(NULL)
  }
  fit_names <- c("M0","M1","A","B","C","D","verify_M0","verify_B","verify_C")
  for (variant in c("primary","verify")) {
    context <- new.env(parent=globalenv())
    context$here <- normalizePath(old_runs)
    context$geno <- genotype
    context$g <- genotype
    if (variant=="primary") {
      context$raw <- cbind(recover$interval,as.data.frame(recover$raw))
      text <- readLines(file.path(old_runs,"code/age_run.R"))
      start <- grep("^smp <- read.delim",text)
      end <- grep("^# W: within-run descriptive",text)
      stopifnot(length(start)==1,length(end)==1)
      text <- text[start:(end-1L)]
    } else {
      context$raw <- recover$raw
      text <- readLines(file.path(old_runs,"verify/code/v_age_contrasts.R"))
      text <- text[grep("^dpa <-",text):length(text)]
      text <- text[!startsWith(text,"raw <- as.matrix(")]
    }
    i <- grep("^  r <- results\\(",text)
    stopifnot(length(i)==1L,!any(grepl("write|saveRDS|unlink|system\\(|source\\(|dir.create|file.rename",text)))
    text <- append(text,"  verify_fit(r,dds)",after=i)
    eval(parse(text=text),context)
    rm(context)
    invisible(gc())
  }
  stopifnot(identical(names(tests),fit_names))
  finish_arrays(inputs,paste0("c01_inputs_",genotype))
  finish_gst(tests,paste0("c01_sites_",genotype))
}
print(sessionInfo())
