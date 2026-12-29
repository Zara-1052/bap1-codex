# Rscript verification/contacts/check_31i3.R
# Fresh reconstruction. Only the published rounded moments can establish
# historical agreement for the deleted runs. Check every saved cell and
# joined query, including every query held out from stream identification.
source("verification/contacts/compare.R")
root <- "../reviews/audit_contacts/prefix_checks"
archive <- rbindlist(lapply(list.files(root, pattern = "_(fullpeak|summit).tsv$", full.names = TRUE), fread))
new <- fread("31_panels/historical/spatial_tests.tsv", na.strings = "NA")
new[, `:=`(archived_n = n, archived_hits = observed, archived_mean = round(null_mean, 3),
          archived_sd = round(null_sd, 3), archived_z = round(z, 3))]
keys <- c("study", "mode", "query", "target")
compare <- merge(new, archive, by = keys, suffixes = c("_new", "_archived"))
differences <- compare[archived_mean_new != archived_mean_archived | archived_sd_new != archived_sd_archived |
                         archived_z_new != archived_z_archived]
fwrite(differences, "verification/contacts/31i3_different_moments.tsv", sep = "\t")
checks <- list(check_columns(new, archive, "10,000-draw historical reconstructions", keys,
    fields = c("archived_n", "archived_hits", "archived_mean", "archived_sd", "archived_z")))
loops <- new[study == "loops" & mode == "fullpeak"]
loops[, `:=`(QuerySet = query, TargetSet = target, log2OE_perm = round(log2OE_perm, 4))]
checks[[2]] <- check_columns(loops, fread("../paper/sources/HM_in_loops_fullpeak_combined.csv"),
    "old loop null significance", c("QuerySet", "TargetSet"), fields = c("p_perm", "padj", "log2OE_perm"),
    exact = "log2OE_perm", tolerance = 1e-12)
write_comparisons(checks, "31i3_prefix_replay.tsv")
