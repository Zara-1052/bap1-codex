# Rscript verification/contacts/check_66l1.R
# Exact same-site counts, coordinate and unit columns and prefix sums.
source("verification/contacts/compare.R")
source("shared/formats.R")
prior <- "/data2/codex/work/retained/noncg/combined"
targets <- strsplit(Sys.getenv("NONCG_CHROMS",paste0("chr",c(1:19,"X","Y","M"),collapse = ",")),",",fixed = TRUE)[[1]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX","")
checks <- list()
for (ch in targets) {
    x <- readRDS(file.path("66_noncg/combined",paste0(ch,".rds")))
    reference <- read_parquet(file.path(prior,paste0(ch,".parquet")))
    qc <- fread(file.path(prior,paste0(ch,"_qc.tsv")))
    checks[[ch]] <- check_columns(x$windows,reference,ch)
    checks[[paste(ch,"support")]] <- check_columns(x$qc,qc,paste(ch,"support"))
}
write_comparisons(checks,paste0("66l1",tag,".tsv"))
