# Rscript verification/contacts/check_30ce.R
# Exact raw counts and central pixels across both map ages. Require 1e-9
# absolute for edgeR and 1e-11 for Pearson correlations after summation,
# with all labels, thresholds and missingness checked exactly. Inherited VC
# statistics are tested independently by check_30ab.R.
source("verification/contacts/compare.R")
loops <- "../reviews/audit_contacts/loops"
original <- "../investigations/contacts/results"
retained <- file.path(Sys.getenv("WORK", "/data2/codex/work"), "retained/contacts")
lab <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/cool/edger_differential/loops_edger/results")
repos <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/loops/outputs")
tbl <- "30_loops/tables"
samples <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
coords <- c("chr1", "start1", "end1", "chr2", "start2", "end2")
exact <- c(coords, "resolution", "age", "cluster", "n", "tested_members", "historical", "finest", "rule", samples)
lab_input <- fread(file.path(tbl, "lab_eligibility.tsv.gz"))[mask == "lab" & autosome == TRUE]
checks <- list()
fitted <- fread(file.path(tbl, "refit_summary.tsv"))
checks[["screens"]] <- check_columns(fitted[rule != "old_choice_bed"], fread(file.path(loops, "refit_summary.tsv")),
    "test screens", c("age", "kb", "rule"), tolerance = 1e-9,
    exact = c("n_selected", "n_mask", "low", "n_test", "up", "down"))
checks[["identity"]] <- check_columns(fread(file.path(tbl, "identity.tsv")), fread(file.path(loops, "identity.tsv")),
    "VC and raw residuals", c("age", "kb", "old", "new"), exact = "n", tolerance = 1e-11)
vc <- readRDS(file.path(tbl, "P13_chr8_VC.rds"))
vc_rows <- version_control <- differences <- list()
alternate <- fread("30_loops/historical/older_edgeR.tsv.gz")
for (tp in c("adult", "P13")) {
    fitted <- fread(file.path(tbl, paste0(tp, "_refits.tsv.gz")))
    historical <- fitted[rule == "historical"]
    source <- fread(file.path(lab, paste0("edger_3x3_loops_", tp, "_annotated.pre_bivalent_2026-12-19.tsv")))
    checks[[paste(tp, "historical")]] <- check_columns(historical, source, paste(tp, "pre-bivalent source"),
        fields = c(coords, "resolution", "logFC", "logCPM", "PValue", "FDR", "direction"), exact = coords, tolerance = 1e-9)
    for (type in c("refits", "cluster")) {
        file <- paste0(tp, "_", type, ".tsv.gz")
        x <- if (type == "refits") fitted[rule != "old_choice_bed"] else fread(file.path(tbl, file))
        y <- fread(file.path(loops, file))
        fields <- setdiff(names(y), c("old_q", "old_p", "old_fc"))
        checks[[paste(tp, type)]] <- check_columns(x, y, paste(tp, type), c("rule", "resolution", "old_id"),
                                                   fields = fields, exact = exact, tolerance = 1e-9)
    }
    for (k in c(5L, 10L, 25L)) {
        key <- paste(tp, k)
        filename <- sprintf("%s_%dkb_observed.tsv.gz", tp, k)
        raw <- fread(file.path(tbl, filename))
        centers <- fread(file.path(tbl, sprintf("%s_%dkb_center.tsv.gz", tp, k)))
        archive <- fread(file.path(loops, filename))
        checks[[paste(key, "raw")]] <- check_columns(raw, archive, paste(key, "raw 3 by 3"),
            keys = "old_id", fields = setdiff(names(archive), c("old_q", "old_p", "old_fc")))
        checks[[paste(key, "current")]] <- check_columns(raw[finest == TRUE], lab_input[age == tp & resolution == k * 1000],
            paste(key, "current native RDS"), keys = coords, fields = c("resolution", "cluster", samples))
        retained_counts <- fread(file.path(retained, sprintf("loops_%s_%dkb.tsv.gz", tp, k)))
        chosen <- historical[resolution == 1000 * k]
        chosen[, central_ctrl_M1 := centers$ctrl_M1[match(old_id, centers$old_id)]]
        checks[[paste(key, "selected")]] <- check_columns(chosen, retained_counts, paste(key, "historical native RDS"),
                                                               keys = coords)
        if (tp == "P13") {
            original_vc <- readRDS(file.path(repos, sprintf("250831-early_outputs/res_%dkb/06_counts_matrix.rds", k)))
            extracted <- vc[resolution == 1000 * k]
            stopifnot(identical(raw[chr1 == "chr8"]$old_id, extracted$old_id))
            old <- original_vc[extracted$old_id, samples]
            vc_rows[[key]] <- rbindlist(lapply(samples, function(s) {
                err <- abs(old[, s] - extracted[[s]])
                data.table(sample = s, kb = k, n = length(err), max_error = max(err), exact = sum(err == 0),
                           close = sum(err < 1e-5), rho = cor(old[, s], extracted[[s]], method = "spearman"))
            }))
        }
        previous <- alternate[age == tp & resolution == 1000L * k]
        older <- source[resolution == k * 1000L]
        checks[[paste(key, "alternate")]] <- check_columns(previous, chosen, paste(key, "version test inputs"),
            fields = c(coords, "old_id", "cluster", samples))
        for (release in c("source", "earlier")) {
            z <- if (release == "source") chosen else previous
            n_input <- fread(file.path(tbl, paste0(tp, "_candidates.tsv.gz")))[resolution == k * 1000L & historical, .N]
            low <- fread(file.path(tbl, "refit_summary.tsv"))[age == tp & kb == k & rule == "historical", low]
            version_control[[paste(key, release)]] <- data.table(age = tp, res_kb = k, version = release,
                 n_input, n_masked = n_input - nrow(z) - low, n_low = low, n_fit = nrow(z),
                 n_up = sum(z$direction == "up_in_mutant"), n_down = sum(z$direction == "down_in_mutant"),
                 diff_calls = sum(z$direction != older$direction),
                 max_diff_lfc = max(abs(z$logFC - older$logFC)), max_diff_fdr = max(abs(z$FDR - older$FDR)),
                 rho_lfc = cor(z$logFC, older$logFC), rho_fdr = cor(z$FDR, older$FDR))
        }
        differences[[key]] <- data.table(chosen[, c(coords, "age", "cluster", "FDR", "logFC", "direction"), with = FALSE],
                                    older_q = previous$FDR, older_fc = previous$logFC, older_direction = previous$direction)[
                                       direction != older_direction]
    }
}
vc_summary <- rbindlist(vc_rows)
checks[["matched VC"]] <- check_columns(vc_summary, fread(file.path(loops, "vc_check.tsv")),
     "P13 chr8 identical VC normalization", c("sample", "kb"), tolerance = 1e-11, exact = c("n", "exact", "close"))
versions <- rbindlist(version_control)
for (release in c("source", "earlier")) {
    file <- if (release == "source") "loop_reproduction_source.tsv" else "loop_reproduction.tsv"
    ref <- fread(file.path(original, file))
    checks[[release]] <- check_columns(versions[version == release], ref, paste("edgeR version", release),
        keys = c("age", "res_kb"), fields = setdiff(names(ref), "n_missing_pixels"), tolerance = 1e-9,
        exact = c("n_input", "n_masked", "n_low", "n_fit", "n_up", "n_down", "diff_calls"))
}
fwrite(versions, "verification/contacts/30e_versions.tsv", sep = "\t")
fwrite(rbindlist(differences), "verification/contacts/30e_version_calls.tsv", sep = "\t")
fwrite(vc_summary, "verification/contacts/30c_p13_vc.tsv", sep = "\t")
write_comparisons(checks, "30ce_native_and_refits.tsv")
