# From research/R in diffbind   Rscript verification/rna/replay_65gs_models.R
# Recreate missing site-level outcomes in memory using the old R fit
# code on the already independently verified q15 fragment count matrix.
# All file-writing statements are excluded and no original script is sourced.
suppressPackageStartupMessages(library(DESeq2))
source("verification/rna/gst_checks.R")
source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
old <- readLines(file.path(old_scale,"code/deseq_scales.R"))
i <- grep("^cd\\$Condition <-",old)
j <- grep("^tag <- paste",old)
stopifnot(length(i)==1L,length(j)==1L)
code <- old[i:(j-1L)]
stopifnot(!any(grepl("write|saveRDS|unlink|system\\(|source\\(",code)))
expressions <- parse(text=code)
record <- read.delim(file.path(old_scale,"results/size_factors.tsv"),colClasses=c(batch="character"))
regions <- ref_gst(old_scale,"peak_windows.tsv.gz")
counts <- gst_counts("feb","q15")
rownames(counts) <- regions$peak_id
stopifnot(identical(record$track,colnames(counts)),identical(regions$peak_id,gst_region("feb")$peak_id))
keys <- list.files(file.path(old_scale,"results/deseq"),pattern="^deseq_summary__.*tsv$")
keys <- sub("[.]tsv$","",sub("^deseq_summary__","",keys))
stopifnot(length(keys)==12L)
compare_model <- function(id) {
  label <- strsplit(id,"__",fixed=TRUE)[[1]]
  s <- new.env()
  s$set <- label[1]
  s$scale <- label[2]
  s$design <- label[3]
  d <- record[record$stage=="adult"&record$batch %in%
             (if (label[1]=="fall2025") c("250724","250917") else "250917"),]
  rownames(d) <- d$track
  s$cd <- d
  s$cnt <- counts[,d$track]
  s$ids <- regions$peak_id
  eval(expressions,s)
  current <- read_scale(file.path("models",paste0(id,".rds")))
  ref <- s$out
  ref$dispersion <- DESeq2::dispersions(s$dds)
  fit <- current$table
  fit$dispersion <- current$dispersion
  checks <- compare_sheet(fit[names(ref)],ref,id,atol=0,rtol=0,hits="padj",signed="log2FC")
  info <- rbind(part4(paste(id,"matrix"),current$design,model.matrix(s$f,s$cd)),
               part4(paste(id,"depth"),current$factors,DESeq2::sizeFactors(s$dds)),
               part4(paste(id,"ids"),rownames(current$design),d$track))
  cat(id,nrow(ref),"regions,",sum(!checks$pass),"field and",sum(!info$pass),"input differences\n")
  write_precise(checks,file.path(gst_checks,paste0("65gs08_",id,".tsv")))
  list(cells=checks,inputs=info)
}
results <- parallel::mclapply(keys,compare_model,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(results,is.list,TRUE))
if(length(failed)) {print(keys[failed]);print(results[[failed[1]]]);stop("Some fit comparisons failed")}
finish_arrays(lapply(results,"[[","inputs"),"s08_inputs")
finish_gst(lapply(results,"[[","cells"),"s08_models")
print(sessionInfo())
