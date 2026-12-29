# Rscript verification/contacts/check_66j1.R
# Require identical observed support, classification and mass. Products
# of binary32 rates can differ at the final logarithm. Allow 1e-8 plus
# 1e-12 relative for chromosome totals and report all nonzero differences.
source("verification/contacts/compare.R")
source("shared/formats.R")
targets <- strsplit(Sys.getenv("NONCG_CHROMS",paste0("chr",1:19,collapse = ",")),",",fixed = TRUE)[[1]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX","")
base <- "/data2/codex/work/retained/noncg/position"
fields <- c("chr","method","comparison","signal","distance","context","local","sign")
checks <- list()
for (ch in targets) {
    x <- readRDS(file.path("66_noncg/position",paste0(ch,".rds")))
    y <- read_parquet(file.path(base,paste0(ch,".parquet")))
    stopifnot(all(x$checks$error <= 1e-5 + 1e-7 * abs(x$checks$mass)),all(x$support$used > 0))
    checks[[ch]] <- check_columns(x$sums,y,ch,fields,tolerance = 1e-8,relative = 1e-12,exact = c("mass","n"))
}
write_comparisons(checks,paste0("66j1",tag,".tsv"))
