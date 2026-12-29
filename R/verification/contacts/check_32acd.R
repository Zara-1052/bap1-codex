# Rscript verification/contacts/check_32acd.R
# Source TSVs have ten significant digits. Use relative 5.01e-10 plus
# 1e-12 absolute for correlations and CVs. Native ICE vectors are compared
# at 1e-10 relative to allow thread reduction order. All labels, missing
# values, admissible bins and raw-tally fields must be exact.
source("shared/formats.R")
source("verification/contacts/compare.R")
out <- "32_promoters/tables"
source <- "../investigations/contacts/results"
prior <- file.path(Sys.getenv("WORK", "/data2/codex/work"), "retained/contacts/maps")
checks <- list()
for (file in c("ice_marginals", "ice_diagnostics", "cooler_juicer", "cooler_juicer_sample_identity")) {
    path <- paste0(file, ".tsv")
    key <- switch(file, ice_marginals = c("age", "sample", "chrom"),
        ice_diagnostics = c("age", "sample"), cooler_juicer = c("age", "sample", "kb"),
        c("age", "kb", "juicer", "cooler"))
    checks[[file]] <- check_columns(fread(file.path(out, path)), fread(file.path(source, path)), file, key,
        tolerance = 1e-12, relative = 5.01e-10, exact = c("n_valid", "n", "same", "finite"))
}
d <- fread(file.path(out, "ice_diagnostics.tsv"))
for (prefix in paste(d$age, d$sample, sep = "_")) {
    x <- readRDS(file.path(out, "ice", paste0(prefix, "_ice.rds")))
    y <- read_npy(file.path(prior, paste0(prefix, "_ice.npy")))
    checks[[prefix]] <- check_columns(data.table(weight = x, valid = is.finite(x) & x > 0),
        data.table(weight = y, valid = is.finite(y) & y > 0), prefix, relative = 1e-10)
}
write_comparisons(checks, "32acd_calibration.tsv")
