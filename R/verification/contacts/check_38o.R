# Rscript verification/contacts/check_38o.R
# Exact groups, sample labels, counts, presence of estimates and direction
# rules. Weighted moments can sum 311,244 terms before centering. Allow
# 5e-10 absolute and 1e-11 relative on correlation and uncertainty rows.
# The raw single-pixel tie cells are judged on discrete assignment as well.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
folder <- gene_table_dir
ref <- "../investigations/gene_contacts/results"
key <- c("population", "assay", "selection", "condition")
repeat_keys <- c("population", "group", "target", "stat")
ranks <- c("population", "group", "target")
contrast <- c("population", "high", "low", "target", "stat")
checks <- list()
files <- list("preference.tsv" = key, "estimates.tsv.gz" = c(key, "target", "split"),
    "omits.tsv.gz" = c(key, "target", "omit"), "repeat_grid.tsv" = repeat_keys, "repeat_peak.tsv" = repeat_keys,
    "contrast_grid.tsv" = contrast, "contrast_peak.tsv" = contrast, "ranks_grid.tsv" = ranks, "ranks_peak.tsv" = ranks,
    "technical.tsv" = repeat_keys, "thresholds.tsv" = c("variant", "age", "side"),
    "tie_sensitivity.tsv" = c("age", "group", "threshold", "key"),
    "mutant_directions.tsv" = c("assignment", "condition", "measured"),
    "mutant_response.tsv" = c("condition", "group", "target", "stat"))
for (file in names(files)) {
    a <- fread(file.path(folder, file))
    b <- fread(file.path(ref, file))
    stopifnot(setequal(names(a), names(b)))
    exact <- c("n", "triples", "rows", "genes", "chromosomes", "supported", "same_direction_rows")
    if (file == "thresholds.tsv") exact <- names(b)
    for (d in list(a, b)) {
        for (column in grep("_lo$|^lo$", names(d), value = TRUE)) {
            upper <- sub("lo$", "hi", column)
            if (upper %in% names(d)) set(d, j = paste0(column, "_excludes_zero"), value = d[[column]] > 0 | d[[upper]] < 0)
        }
    }
    checks[[file]] <- check_columns(a, b, file, files[[file]], tolerance = 5e-10, relative = 1e-11, exact = exact)
}
write_comparisons(checks, "38o_contacts.tsv")
