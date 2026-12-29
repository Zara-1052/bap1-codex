# From research/R in cleave run   Rscript verification/rna/check_16vw.R
source("verification/rna/check_table.R")
out <- "16_external_rna/tables"
ref <- "../investigations/perturbation_rna/results"
checks <- records <- list()
for (file in list.files(ref,pattern = "^continuous_chromatin_.*tsv")) {
  cat(file,"\n")
  if (grepl("input_checksums",file)) {
    prior <- read.delim(file.path(ref,file))
    paths <- file.path("/data2/codex",prior$path)
    stopifnot(all(file.exists(paths)))
    prior$observed_bytes <- file.size(paths)
    prior$observed_sha256 <- vapply(paths,function(f) digest::digest(file = f,algo = "sha256"),character(1))
    records[[file]] <- data.frame(file,prior)
    next
  }
  comparison <- "/data2/codex/work/scratch/perturbation_rna/continuous_chromatin_regression_check"
  a <- data.table::fread(file.path(out,file),data.table = FALSE,nThread = 1)
  if (file.exists(file.path(comparison,file))) {
    archived <- data.table::fread(file.path(comparison,file),data.table = FALSE,nThread = 1)
    name <- paste0("regression_check_",file)
    checks[[name]] <- compare_sheet(a,archived,name,atol = 1e-9,rtol = 1e-9,
      signed = c("pearson","median","smallest","largest","estimate","lo","hi","score","brd4","etv1","top1_2b"))
  }
  if (file == "continuous_chromatin_common.tsv.gz") {
    a <- data.table::fread(file.path(out,"continuous_chromatin_common_first_export.tsv.gz"),
                           data.table = FALSE,nThread = 1)
  }
  b <- data.table::fread(file.path(ref,file),data.table = FALSE,nThread = 1)
  checks[[file]] <- compare_sheet(a,b,file,atol = 1e-9,rtol = 1e-9,
    signed = c("pearson","median","smallest","largest","estimate","lo","hi","score","brd4","etv1","top1_2b"))
}
records <- do.call(rbind,records)
write.table(records,"verification/rna/16vw_inputs.tsv",sep = "\t",quote = FALSE,row.names = FALSE)
write_checks(do.call(rbind,checks),"verification/rna/16vw.tsv")
stopifnot(all(records$sha256 == records$observed_sha256),all(records$bytes == records$observed_bytes))
