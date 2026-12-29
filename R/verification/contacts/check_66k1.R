# Rscript verification/contacts/check_66k1.R
# All selected keys, measurements and context labels are stored exactly.
# Quantile interpolation may introduce a last binary64 digit.
source("verification/contacts/compare.R")
source("66_noncg/feature_tables.R")
old <- "../investigations/noncg/results"
out <- "66_noncg/tables"
tiles <- readRDS("66_noncg/motifs/chosen.rds")
original <- typed_features(read_parquet("/data2/codex/work/retained/noncg/intratile/chosen.parquet"))
summary <- fread(file.path(out,"intratile_selection.tsv"))
tracks <- function(folder) fread(file.path(folder,"intratile_tracks.tsv"),na.strings = c("NA",""),
                                colClasses = c(batch = "character"))
write_comparisons(list(
    check_columns(tiles,original,"extreme membership"),
    check_columns(summary,fread(file.path(old,"intratile_selection.tsv")),"decile cuts","selector",
                    tolerance = 1e-14,exact = c("n_low","n_high","n_eligible")),
    check_columns(tracks(out),tracks(old),"library assignment")
),"66k1.tsv")
