# Rscript verification/contacts/check_34t1.R
# Every reference count, observed count, quality check and unrounded
# sum should match exactly. Verify all 19 files and six archived inputs.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
folder <- file.path(axis_tables,"deep")
chromosomes <- paste0("chr",1:19)
partial <- Sys.getenv("DEEP_CHECK_ONLY","")
if (nzchar(partial)) chromosomes <- strsplit(partial,",",fixed = TRUE)[[1]]
checks <- list()
for (ch in chromosomes) {
    x <- readRDS(file.path(folder,paste0(ch,".rds")))
    y <- read_parquet(file.path(axis_retained,"deep",paste0(ch,".parquet")))
    checks[[ch]] <- check_columns(x,y,ch,keys = c("chrom","start"))
}
if (!nzchar(partial)) {
    old <- fread(file.path(axis_prior,"deep_files.tsv"))
    files <- data.table(path = old$path, bytes = file.size(old$path),
         sha256 = vapply(old$path,digest::digest,"",file = TRUE,algo = "sha256"))
    checks$files <- check_columns(files,old,"archived deep inputs","path")
}
suffix <- if (nzchar(partial)) paste0("_",paste(chromosomes,collapse = "_")) else ""
write_comparisons(checks,paste0("34t1",suffix,".tsv"))
