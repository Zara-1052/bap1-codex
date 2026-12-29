# Rscript verification/contacts/check_34a2.R
# Compare every fragment count with featureCounts using the full BED key.
source("verification/contacts/compare.R")
folder <- "34_regional/tables"
target <- fread(file.path(folder, "rna_bin_counts.tsv.gz"))
checks <- stats <- list()
for (s in names(target)[-(1:3)]) {
    d <- fread(file.path(folder, "rna_by_blocks", paste0(s, ".tsv.gz")))
    z <- fread(file.path(folder, "rna_by_blocks", paste0(s, "_qc.tsv")))
    stopifnot(all(d$chrom == target$chrom), all(d$start == target$start), all(d$end == target$end))
    delta <- d$fragments - target[[s]]
    if (any(delta != 0L)) {
        changed <- d[delta != 0L]
        changed[, featureCounts := target[[s]][delta != 0L]]
        fwrite(changed, file.path("verification/contacts", paste0("34a2_", s, "_differences.tsv")), sep = "\t")
    }
    stats[[s]] <- data.table(sample = s, bins = nrow(d), assigned = sum(d$fragments),
        ties = sum(z$ties), support_ties_resolved = sum(z$solved_by_support),
        different_bins = sum(delta != 0L), greatest = max(abs(delta)))
    setnames(d, "fragments", s)
    checks[[s]] <- check_columns(d, target, s, c("chrom", "start", "end"), fields = s)
}
print(rbindlist(stats))
fwrite(rbindlist(stats), "verification/contacts/34a2_summary.tsv", sep = "\t")
write_comparisons(checks, "34a2_blocks.tsv")
