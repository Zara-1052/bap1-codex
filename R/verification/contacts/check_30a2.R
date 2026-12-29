# Rscript verification/contacts/check_30a2.R
# Keep the original 1e-9 criterion for every probability and log effect.
# Compare the source audit's fixed DGE analysis to the archived result rows.
# Also quantify, without relabeling them as exact matches, any failures on
# independently estimated dispersions from 30a and this fixed-count control.
source("verification/contacts/compare.R")
root <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/loops/outputs")
tags <- c(adult = "250402-late_outputs", P13 = "250831-early_outputs")
m <- fread("30_loops/historical/frozen_vc.tsv.gz")
rebuilt <- fread("30_loops/historical/vc_models.tsv.gz")
checks <- outside <- list()
for (tp in names(tags)) for (k in c(5L, 10L, 25L)) {
    key <- paste(tp, k)
    original <- fread(file.path(root, tags[[tp]], sprintf("edgeR_results_res_%dkb", k),
                                "primary_analysis/all_results_primary.tsv"))
    saved <- m[age == tp & kb == k]
    fresh <- rebuilt[age == tp & resolution == k * 1000L]
    stopifnot(identical(original$loop_id, saved$old_id), identical(original$loop_id, fresh$old_id))
    saved[, called := FDR < .05]
    original[, called := FDR < .05]
    checks[[key]] <- check_columns(saved, original, paste(key, "fixed DGE"),
        fields = c("logFC", "PValue", "FDR", "F", "called"), tolerance = 1e-9)
    z <- data.table(age = tp, kb = k, id = fresh$old_id, original_P = original$PValue,
                    original_q = original$FDR, from_HDF5_P = fresh$old_p, from_HDF5_q = fresh$old_q,
                    from_saved_DGE_P = saved$PValue, from_saved_DGE_q = saved$FDR,
                    refit_P = saved$refit_PValue, refit_q = saved$refit_FDR,
                    changed_call = (fresh$old_q < .05) != original$called)
    outside[[key]] <- z[abs(original_P - from_HDF5_P) > 1e-9 | abs(original_q - from_HDF5_q) > 1e-9]
    cat(key, "largest tagwise dispersion change", max(abs(saved$old_tag - saved$new_tag)),
        "new dispersion vs HDF5", max(abs(saved$refit_PValue - fresh$old_p)), "\n")
}
print(rbindlist(outside))
fwrite(rbindlist(outside), "verification/contacts/30a_dispersion_differences.tsv", sep = "\t")
write_comparisons(checks, "30a2_fixed_dge.tsv")
