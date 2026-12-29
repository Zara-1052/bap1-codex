# Rscript verification/chromatin/trace_21c.R from research/R
# Locate every nonzero numerical residual identified in check_21c.R.
source("shared/formats.R")
source("21_variant/arm_effects.R")
library(data.table)
setDTthreads(1L)
source("verification/chromatin/arm_reference.R")
directory <- Sys.getenv("BAP1_ARM_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_arms"))
affected <- list()
for (chr in chromosomes_mm10) {
  profile <- fread(file.path(arm_proof,paste0("21c_",chr,".tsv")))
  fields <- profile[different>0,field]
  if (!length(fields)) next
  keys <- c("id","chrom","band","center","reference")
  columns <- c(keys,fields)
  y <- read_parquet(file.path(replayed,paste0(chr,".parquet")),columns)
  x <- rbindlist(lapply(0:5,function(b) {
    rbindlist(lapply(c("lineage","atac","ub"),function(ref) {
      d <- readRDS(arm_file(directory,chr,ref,b))
      d[, ..columns]
    }))
  }))
  stopifnot(all(x$id==y$id),all(x$band==y$band))
  for (field in fields) {
    i <- which(x[[field]]!=y[[field]])
    affected[[paste(chr,field)]] <- cbind(x[i, ..keys],field=field,computed=x[[field]][i],
                                         archived=y[[field]][i],gap=x[[field]][i]-y[[field]][i])
  }
}
mismatches <- rbindlist(affected)
print(mismatches)
fwrite(mismatches,file.path(arm_proof,"21c_records.tsv"),sep="\t")
