# Rscript verification/contacts/check_30ab.R
# Coordinates, tested IDs, BH calls, fractional counts and choices are exact.
# VC intensities pass through 15 significant digit text and can exceed 10,000.
# Use 1e-8 absolute for their sums (the source audit's h5 tolerance) and 1e-9
# for the edgeR estimates, including dispersion refitting and text serialization.
suppressPackageStartupMessages(library(edgeR))
source("verification/contacts/compare.R")
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
root <- file.path(repos, "mariner_hi-c/loops/outputs")
tags <- c(adult = "250402-late_outputs", P13 = "250831-early_outputs")
archives <- "../reviews/audit_contacts/loops"
current <- file.path(lab, "hic/cool/edger_differential/loops_edger/results")
tbl <- "30_loops/tables"
hist <- "30_loops/historical"
samples <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
coords <- c("chr1", "start1", "end1", "chr2", "start2", "end2", "resolution")
windows <- fread(file.path(hist, "vc_windows.tsv.gz"))
models <- fread(file.path(hist, "vc_models.tsv.gz"))
scales <- fread(file.path(hist, "vc_libraries.tsv"))
summary_vc <- fread(file.path(hist, "vc_summary.tsv"))
checks <- list(check_columns(summary_vc, fread(file.path(archives, "h5_sums.tsv")),
                             "HDF5 eligibility", c("age", "kb"), names(summary_vc)))
for (tp in names(tags)) {
    source_folder <- file.path(root, tags[[tp]])
    for (k in c(5L, 10L, 25L)) {
        pre <- paste(tp, k)
        folder <- file.path(source_folder, sprintf("res_%dkb", k))
        m <- file.path(source_folder, sprintf("edgeR_results_res_%dkb/primary_analysis", k))
        old <- fread(file.path(m, "all_results_primary.tsv"))
        old_dge <- readRDS(file.path(m, "edgeR_dge_object.rds"))
        old_counts <- readRDS(file.path(folder, "06_counts_matrix.rds"))
        old_table <- fread(file.path(folder, "06_counts_matrix.tsv"), header = TRUE)
        setnames(old_table, 1L, "old_id")
        d <- windows[age == tp & resolution == 1000 * k]
        stopifnot(identical(rownames(old_counts), d$old_id), identical(colnames(old_counts), samples),
                  identical(rownames(old_dge$counts), old$loop_id), identical(colnames(old_dge$counts), samples),
                  identical(d[passed == TRUE]$old_id, old$loop_id))
        checks[[paste(pre, "tsv")]] <- check_columns(d, old_table, paste(pre, "VC exported matrix"),
                                                        tolerance = 1e-8)
        checks[[paste(pre, "rds")]] <- check_columns(d, as.data.table(old_counts), paste(pre, "VC binary matrix"),
                                                        tolerance = 1e-8)
        checks[[paste(pre, "dge")]] <- check_columns(d[passed == TRUE], as.data.table(old_dge$counts),
                                                       paste(pre, "VC model counts"), tolerance = 1e-8)
        checks[[paste(pre, "tmm")]] <- check_columns(scales[age == tp & kb == k], as.data.table(old_dge$samples),
             paste(pre, "VC TMM"), fields = c("group", "lib.size", "norm.factors"),
             tolerance = 1e-10, relative = 1e-14)
        z <- models[age == tp & resolution == 1000 * k]
        z[, called := old_q < .05]
        old <- old[, .(chr1, start1, end1, chr2, start2, end2, old_id = loop_id, old_fc = logFC,
                       old_q = FDR, old_p = PValue, old_logCPM = logCPM, old_F = F, called = FDR < .05)]
        checks[[paste(pre, "model")]] <- check_columns(z, old, paste(pre, "VC statistics"),
            keys = "old_id", exact = coords, tolerance = 1e-9)
        exported <- fread(file.path(source_folder, sprintf("bedpe_final/%dkb_all_loops.bedpe", k)))
        checks[[paste(pre, "export")]] <- check_columns(z, exported[, .(old_q = FDR)], paste(pre, "VC export"),
                                                             tolerance = 1e-9)
    }
    cands <- fread(file.path(tbl, paste0(tp, "_candidates.tsv.gz")))
    saved <- fread(file.path(archives, paste0(tp, "_candidates.tsv.gz")))
    checks[[paste(tp, "all")]] <- check_columns(cands, saved, paste(tp, "candidate graph"),
        keys = c("resolution", "old_id"), exact = c(coords, "cluster", "n", "historical", "finest"), tolerance = 1e-9)
    former <- cands[historical == TRUE][order(cluster)]
    former[, `:=`(FDR = old_q, logFC = old_fc, n_overlaps = n)]
    for (subfolder in c("bedpe_final/merged_all_loops_nonredundant.bedpe", "merged_loops/merged_all_results.tsv")) {
        old <- fread(file.path(source_folder, subfolder))
        checks[[paste(tp, subfolder)]] <- check_columns(former, old, paste(tp, subfolder),
            fields = c(coords, "FDR", "logFC", "n_overlaps"), exact = c(coords, "n_overlaps"), tolerance = 1e-9)
    }
    relative <- file.path("mariner_hi-c/loops/outputs", tags[[tp]], "bedpe_final/merged_all_loops_nonredundant.bedpe")
    stopifnot(length(unique(tools::md5sum(c(file.path(repos, relative), file.path(lab, "hic/cool", relative))))) == 1L)
    finest <- cands[finest == TRUE]
    finest[, `:=`(group = cluster, n_in_group = n, same_as_old = historical)]
    now <- fread(file.path(current, paste0("finest_nonredundant_", tp, ".bedpe")))
    checks[[paste(tp, "finest")]] <- check_columns(finest, now, paste(tp, "finest lab selection"), keys = "group")
}
write_comparisons(checks, "30ab_vc_and_candidates.tsv")
