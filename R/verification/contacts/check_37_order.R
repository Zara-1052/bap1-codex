# Rscript verification/contacts/check_37_order.R
# Reconcile every required sample, JSON identity, emitted RDS and every
# field consumed by 19d. Other columns are also tested using the original
# 37e criteria. Keep the stricter bitwise counts separately.
source("verification/contacts/compare.R")
root <- "verification/contacts/network_order"
out <- "37_nuclear/tables"
records <- extra <- list()
for (study in c("lab100","lab25","public_unmasked","public_extended")) {
    grid <- readRDS(file.path(out, paste0(study,"_grid.rds")))
    for (sample in grid$sources$sample) {
        tag <- paste(study, sample, sep = "/")
        path <- file.path(root, tag)
        meta <- jsonlite::fromJSON(paste0(path, ".json"))
        stopifnot(meta$details$sample == sample, meta$details$bin_size == grid$resolution,
                  meta$details$n == sum(grid$chosen[, sample]),
                  digest::digest(file = paste0(path, ".rds"), algo = "sha256") == meta$bins_sha,
                  digest::digest(file = paste0(path, "_blocks.rds"), algo = "sha256") == meta$blocks_sha)
        comparisons <- fread(paste0(path, "_checks.tsv"))
        stopifnot(nrow(comparisons) == 139L, sum(comparisons$used_in_19d) == 28L,
                  all(comparisons$failures[comparisons$used_in_19d] == 0))
        unused <- comparisons[used_in_19d == FALSE & different > 0L]
        if (nrow(unused)) {
            stopifnot(all(grepl("_oe_", unused$field)), all(unused$max_abs <= 1e-9),
                      all(unused$failures == unused$different))
            extra[[tag]] <- unused
        }
        records[[tag]] <- data.table(study, sample, bins = meta$details$n,
                    cells_19d = sum(comparisons$n[comparisons$used_in_19d]),
                    different_19d = sum(comparisons$different[comparisons$used_in_19d]),
                    other_numerical = sum(unused$different), max_other = max(c(0, unused$max_abs)),
                    sha256 = meta$bins_sha)
    }
}
result <- rbindlist(records)
stopifnot(nrow(result) == 31L, !anyDuplicated(result, by = c("study","sample")), all(result$different_19d == 0))
write_precise(result, "verification/contacts/37_order.tsv")
write_precise(rbindlist(extra), "verification/contacts/37_order_other.tsv")
print(result[, .(samples = .N, cells = sum(cells_19d), different = sum(different_19d),
                 max_other = max(max_other)), by = study])
cat("Saved all 31 map identities and counts for 19d in verification/contacts/37_order.tsv\n")
