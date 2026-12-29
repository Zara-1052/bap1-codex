# Rscript verification/contacts/check_66g1.R
# Match every signal, site mean, interval index, mask and count at the
# stored precision. Panel row identifiers can repeat across chromosomes.
source("verification/contacts/compare.R")
source("shared/formats.R")
targets <- strsplit(Sys.getenv("NONCG_CHROMS", paste0("chr",1:19,collapse = ",")), ",", fixed = TRUE)[[1L]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX", "")
checks <- list()
for (ch in targets) {
    d <- readRDS(file.path("66_noncg/panel",paste0(ch, ".rds")))
    ref <- read_parquet(file.path("/data2/codex/work/retained/noncg/panel", paste0(ch,".parquet")))
    stopifnot(setequal(names(d), names(ref)), !anyDuplicated(d$row))
    checks[[ch]] <- check_columns(d,ref,ch)
}
write_comparisons(checks,paste0("66g1",tag,".tsv"))
