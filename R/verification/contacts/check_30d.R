# Rscript verification/contacts/check_30d.R
# Fresh edgeR with the same release. Use the audit's 1e-9 absolute bound on
# log2 effects and probabilities. Require exact coordinates, counts and calls.
source("verification/contacts/compare.R")
current <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/cool/edger_differential/loops_edger/results")
archives <- "../reviews/audit_contacts/loops"
tbl <- "30_loops/tables"
count_names <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
coords <- c("chr1", "start1", "end1", "chr2", "start2", "end2", "resolution")
estimates <- c("logFC", "logCPM", "PValue", "FDR")
records <- fread(file.path(tbl, "lab_loops.tsv.gz"))
eligibility <- fread(file.path(tbl, "lab_eligibility.tsv.gz"))
checks <- changed <- list()
for (tp in c("adult", "P13")) {
    now <- fread(file.path(current, paste0("edger_3x3_loops_", tp, ".tsv")))
    refits <- fread(file.path(archives, paste0(tp, "_refits.tsv.gz")))
    src <- records[age == tp & mask == "lab"]
    bed <- records[age == tp & mask == "bed"]
    checks[[tp]] <- check_columns(src, now, paste(tp, "current lab edgeR"),
        fields = c(coords, "loop_id", estimates, "direction", "span"), exact = c(coords, "span"), tolerance = 1e-9)
    checks[[paste(tp, "bed")]] <- check_columns(bed, refits[rule == "finest"], paste(tp, "finest BED refit"),
        keys = coords, fields = c(count_names, estimates, "direction"), exact = count_names, tolerance = 1e-9)
    before <- eligibility[age == tp & mask == "lab"]
    after <- eligibility[age == tp & mask == "bed"]
    checks[[paste(tp, "flags")]] <- check_columns(before, after, paste(tp, "identical candidates and counts"),
        fields = c(coords, count_names))
    joined <- merge(src, bed, by = coords, all = TRUE, suffixes = c("_lab", "_bed"))
    delta <- joined[is.na(direction_lab) | is.na(direction_bed) | direction_lab != direction_bed]
    delta[, age := tp]
    changed[[tp]] <- delta[, c("age", coords, "logFC_lab", "logFC_bed", "FDR_lab", "FDR_bed",
                               "direction_lab", "direction_bed"), with = FALSE]
    cat(tp, "mask changes by arm", sum(before$first_mask != after$first_mask),
        sum(before$second_mask != after$second_mask), "\n")
    print(table(joined$direction_lab, joined$direction_bed, useNA = "always"))
}
fwrite(rbindlist(changed), "verification/contacts/30d_mask_changes.tsv", sep = "\t", na = "NA")
write_comparisons(checks, "30d_lab_and_bed.tsv")
