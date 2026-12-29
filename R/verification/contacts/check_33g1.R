# Rscript verification/contacts/check_33g1.R
# Exact masks and site counts. Means were printed with 10 digits.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "33_compartments/tables"
original <- "../investigations/contacts/results"
cache <- "/data2/codex/work/retained/contacts/trans"
sources <- fread(file.path(out, "trans_sources.tsv"))
expected <- fread(file.path(original, "trans_files.tsv"))
expected[, now := vapply(path, function(f) digest::digest(file = f, algo = "sha256"), "")]
stopifnot(all(expected$now == expected$sha256),
          all(sources$sha256 == expected$sha256[match(sources$file, expected$path)]))
write_precise(expected, "verification/contacts/33g1_inputs.tsv")
panels <- readRDS(file.path(out, "trans_panels.rds"))
tests <- list(
    check_columns(panels$stable, fread(file.path(original, "trans_reference.tsv.gz")),
                  "both ages", tolerance = 1e-15, relative = 5e-10, exact = c("n","b100","early_ac","adult_ac")),
    check_columns(panels$early, read_parquet(file.path(cache, "early_reference.parquet")), "P12 reference"),
    check_columns(fread(file.path(out, "early_partner_reference.tsv.gz")),
                  fread(file.path(original, "early_partner_reference.tsv.gz")), "P12 names"))
write_comparisons(tests, "33g1.tsv")
