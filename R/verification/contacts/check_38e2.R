# Rscript verification/contacts/check_38e2.R
# Every assigned 5 kb fragment count and the full keys must be identical.
source("verification/contacts/compare.R")
out <- "38_gene_contacts/tables"
target <- fread(file.path(out, "rna_5kb_counts.tsv.gz"))
checks <- stats <- list()
for (s in names(target)[-(1:3)]) {
    d <- fread(file.path(out, "rna_by_blocks", paste0(s, ".tsv.gz")))
    qc <- fread(file.path(out, "rna_by_blocks", paste0(s, "_qc.tsv")))
    stopifnot(all(d$chrom == target$chrom), all(d$start == target$start), all(d$end == target$end))
    delta <- d$fragments - target[[s]]
    if (any(delta != 0L)) {
        changed <- d[delta != 0L]
        changed[, featureCounts := target[[s]][delta != 0L]]
        fwrite(changed, file.path("verification/contacts", paste0("38e2_", s, "_differences.tsv")), sep = "\t")
    }
    stats[[s]] <- data.table(sample = s, bins = nrow(d), assigned = sum(d$fragments),
        ties = sum(qc$ties), support_ties_resolved = sum(qc$solved_by_support),
        different_bins = sum(delta != 0L), greatest = max(abs(delta)))
    setnames(d, "fragments", s)
    checks[[s]] <- check_columns(d, target, s, c("chrom", "start", "end"), fields = s)
}
print(rbindlist(stats))
fwrite(rbindlist(stats), "verification/contacts/38e2_summary.tsv", sep = "\t")
write_comparisons(checks, "38e2_blocks.tsv")
