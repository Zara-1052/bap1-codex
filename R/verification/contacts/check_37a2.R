# Rscript verification/contacts/check_37a2.R
# Verify all source inventory rows and the review's 15 original digests.
source("verification/contacts/compare.R")
reference <- "../investigations/nuclear/results"
current <- "37_nuclear/tables"
inventory <- list()
for (file in c("nature_files.tsv", "geo_files.tsv", "supplements_files.tsv", "runs_sources.tsv",
               "mega_sheets.tsv", "other_sheets.tsv")) {
    a <- fread(file.path(current, file), sep = "\t", strip.white = FALSE)
    b <- fread(file.path(reference, file), sep = "\t", strip.white = FALSE)
    inventory[[file]] <- check_columns(a, b, file)
}
uncompressed_hash <- function(file) {
    input <- if (endsWith(file, ".gz")) gzfile(file, "rb") else file(file, "rb")
    on.exit(close(input))
    digest::digest(readBin(input, "raw", n = 1e8), algo = "sha256", serialize = FALSE)
}
published <- fread("../reviews/final/panel_checks.tsv")
published[, observed := vapply(file.path(reference, file), uncompressed_hash, "")]
stopifnot(nrow(published) == 15L, all(published$original == published$observed),
          all(published$original == published$recomputed))
fwrite(published, "verification/contacts/37_panel_digests.tsv", sep = "\t")
write_comparisons(inventory, "37a2.tsv")
