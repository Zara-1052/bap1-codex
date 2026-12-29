# Rscript verification/contacts/check_66k4.R
# Require exact reference counts and each paired segment, every
# measurement and all coordinate-to-observation assignments.
source("verification/contacts/compare.R")
source("shared/formats.R")
targets <- strsplit(Sys.getenv("NONCG_CHROMS",paste0("chr",1:19,collapse = ",")),",",fixed = TRUE)[[1]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX","")
prior <- "/data2/codex/work/retained/noncg/matched_dna"
checks <- list()
for (ch in targets) for (type in c("pairs","observations")) {
    key <- paste0(ch,"_",type)
    actual <- readRDS(file.path("66_noncg/motifs",paste0(key,".rds")))
    earlier <- read_parquet(file.path(prior,paste0(key,".parquet")))
    checks[[key]] <- check_columns(actual,earlier,key)
}
write_comparisons(checks,paste0("66k4",tag,".tsv"))
