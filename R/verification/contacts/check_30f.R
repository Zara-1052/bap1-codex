# Rscript verification/contacts/check_30f.R
# Labels, BED intervals, overlap flags and distances are discrete.
source("verification/contacts/compare.R")
current <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/cool/edger_differential/loops_edger/results")
archive <- "../reviews/audit_contacts/loops"
output <- "30_loops/tables"
keys <- c("chrom", "start", "end")
checks <- list()
for (tp in c("adult", "P13")) {
    arms <- fread(file.path(output, paste0(tp, "_anchor_labels.tsv.gz")))
    stopifnot(!anyDuplicated(arms, by = keys))
    if (tp == "adult") {
        retained <- fread(file.path(archive, "anchor_labels.tsv.gz"))
        checks[["all"]] <- check_columns(arms, retained, "all corrected and previous adult intervals", keys)
    }
    for (version in c("current", "before_revision")) {
        suffix <- if (version == "current") ".tsv" else ".pre_bivalent_2026-12-19.tsv"
        original <- fread(file.path(current, paste0("edger_3x3_loops_", tp, "_annotated", suffix)))
        for (j in 1:2) {
            ref <- original[, .(chrom = get(paste0("chr", j)), start = get(paste0("start", j)),
                end = get(paste0("end", j)), type = get(paste0("anchor", j, "_type")),
                ac = get(paste0("anchor", j, "_H3K27ac")), me3 = get(paste0("anchor", j, "_H3K27me3")),
                k4me3 = get(paste0("anchor", j, "_H3K4me3")), ub = get(paste0("anchor", j, "_K119ub")),
                k4me1 = get(paste0("anchor", j, "_H3K4me1")), ctcf = get(paste0("anchor", j, "_CTCF")),
                distance = get(paste0("anchor", j, "_distance_to_tss")))]
            labels <- arms[ref[, ..keys], on = keys]
            measured <- labels[, .(chrom, start, end, type = if (version == "current") legacy_type else legacy_before_revision,
                ac = legacy_ac, me3 = legacy_me3, k4me3 = legacy_k4me3, ub = legacy_ub,
                k4me1 = legacy_k4me1, ctcf = legacy_ctcf, distance = legacy_distance)]
            stage <- paste(tp, version, "arm", j)
            checks[[stage]] <- check_columns(measured, ref, stage)
        }
    }
}
write_comparisons(checks, "30f_anchor_states.tsv")
