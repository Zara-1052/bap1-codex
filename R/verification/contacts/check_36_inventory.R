# Reconcile original tables and the fitted cross-product arrays with
# the actual field-by-field checks. Inputs and archival hashes are
# separately accounted for by check_36_sources.R.
source("verification/contacts/architecture.R")
path <- "verification/contacts"
names <- list.files(original36)
evidence <- list.files(path, "^36[a-z][0-9]*[.]tsv$")
tests <- rbindlist(lapply(evidence, function(file) {
    x <- fread(file.path(path, file))
    if (!all(c("stage","field","failures") %in% names(x))) return(NULL)
    x[, table := file]
    x
}))
origins <- fread(file.path(path,"36_sources.tsv"))
groups <- c("hashes.tsv","inputs.tsv","retained.tsv")
lookup <- c("ipf_test.tsv" = "Newton versus least squares","lab_depth.tsv" = "depth",
            "recheck.tsv" = "round-trip discrepancies")
results <- rbindlist(lapply(names, function(file) {
    if (file %in% groups) {
        group_name <- sub("[.]tsv$", "", file)
        z <- origins[group == group_name]
        return(data.table(file, product = "36_sources.tsv", evidence = "36_sources.tsv",
             fields = 2, values = nrow(z) * 2, failed = sum(!z$equal), role = "input or result inventory"))
    }
    product <- sub("[.]npz$", ".rds", file)
    stage_name <- if (file %in% names(lookup)) lookup[[file]] else sub("[.]npz$", "", file)
    found <- tests[stage == stage_name]
    if (!nrow(found)) stop("No comparison for ", file)
    stopifnot(file.exists(file.path(tables36,product)))
    data.table(file, product, evidence = paste(unique(found$table),collapse = ","),
               fields = nrow(found), values = sum(found$n), failed = sum(found$failures),
               role = if (file == "archive_members.tsv.gz") "supplied filenames, independent S4 flags" else
                 if (file %in% c("color_checks.tsv.gz","pair_checks.tsv.gz")) "complete retained unisex checkpoint" else
                 if (file == "chd4_manifest.tsv") "retained chromosome-pair blocks" else "calculation")
}))
stopifnot(nrow(results) == length(names), sum(results$failed) == 0L)
write_precise(results, file.path(path,"36_inventory.tsv"))
print(results[, .(tables = .N, failed = sum(failed)), by = role])
# Verify that every original model family and provisional release remains
# traceable. An evidence row alone does not establish independent inputs.
sources <- fread(file.path(path,"coverage.tsv"))
inventory <- fread("verification/source_inventory.tsv")
required <- inventory[grepl("^(investigations|reviews)/architecture/", source), unique(source)]
missing <- setdiff(required,sources$source)
if (length(missing)) { print(missing); stop("Unmapped architecture sources") }
cat("Saved comparisons for", nrow(results), "products and found", length(required), "source paths\n")
