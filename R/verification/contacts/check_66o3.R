# Rscript verification/contacts/check_66o3.R
# Same optimizer and score. Require all weight and balance values within
# 1e-9 absolutely, without changing an assignment or reported interval.
# Printed model summaries allow a further 5.1e-9 relative.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
fresh <- readRDS(file.path(out,"calibration_weights.rds"))$weights
reference <- read_parquet(file.path(old,"calibration_weights.parquet"))
checks <- list(check_columns(fresh,reference,"weights",c("row","id"),tolerance = 1e-9))
keys <- list(balance = c("model","covariate"),matched_libraries = c("model","subset","track"),matched = c("model","subset"))
for (name in names(keys)) {
    file <- paste0("calibration_",name,".tsv")
    x <- fread(file.path(out,file),na.strings = c("NA",""))
    y <- fread(file.path(old,file),na.strings = c("NA",""))
    fields <- keys[[name]]
    checks[[name]] <- check_columns(x,y,name,fields,tolerance = 1e-9,
             relative = if (name == "matched") 5.1e-9 else 0,exact = c("n_loss","n_other","n_ctrl","n_mut","df","n_batch_perm","n_pair_perm","replicate"))
    if (name == "matched") {
        z <- merge(x,y,by = fields)
        for (field in c("ci95_low","ci95_high","diff_log2ratio")) {
            stopifnot(identical(sign(z[[paste0(field,".x")]]),sign(z[[paste0(field,".y")]])))
        }
    }
}
write_comparisons(checks,"66o3.tsv")
