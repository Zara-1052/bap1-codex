# 37_nuclear/section_37i_seven_maps.R
# Do independent transcript lists from three perturbations predict changes in their own maps?
# Unit  one long transcript row or one aggregate map comparison
# Inputs  14a contact transcripts, 37d1 map order, 37e and 37f scores
# Outputs  37_nuclear/tables/{transcript_checks.tsv,transcript_scores.tsv.gz,public_seven.tsv.gz}
# Working directory  research/R. Rscript 37_nuclear/section_37i_seven_maps.R

suppressPackageStartupMessages({ library(data.table); library(Matrix); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/locus_contacts.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
genes <- fread("14_perturbations/tables/long_transcripts.tsv.gz")
maps <- fread(file.path(out, "public_maps.tsv"))$sample
comparisons <- data.table(comparison = c("Etv1d8", "Brd4d8", "Top1_2bd8", "Etv1d14", "Brd4d14", "development"),
                          reference = maps[c(1, 1, 1, 3, 3, 1)], numerator = maps[c(2, 5, 6, 4, 7, 3)])
methods <- c("balanced_oe_enh", "balanced_preference_enh", "raw_preference_enh", "balanced_uniform_enh")
minimum_support <- .5
settings <- list(individual = c(rep("public_unmasked", 4L), rep("public_extended", 3L)),
                 common = rep("public_common", 7L))

# 37i.1  Follow one library pair through the log2 contrast -----------------
# The day-14 Brd4 readout compares set B to the available set A control.
# A shared mask changes both the observed and the expected counts.
aggregate_changes <- list()
for (mask in names(settings)) {
    estimates <- rbindlist(lapply(unique(settings[[mask]]), function(study) {
        fread(file.path(out, paste0(study, "_contrasts.tsv.gz")))[omit == "none"]
    }))
    wide <- dcast(estimates, scale + metric + contrast ~ sample, value.var = "log2")
    aggregate_changes[[mask]] <- rbindlist(lapply(seq_len(nrow(comparisons)), function(i) {
        row <- comparisons[i]
        before <- wide[[row$reference]]
        after <- wide[[row$numerator]]
        data.table(mask, wide[, .(scale, metric, contrast)], comparison = row$comparison,
                   reference = row$reference, numerator = row$numerator,
                   base = before, after = after, change = after - before)
    }))
}
seven <- rbindlist(aggregate_changes)
print(seven[mask == "common" & scale == "balanced" & metric == "preference" &
             contrast == "brd4_tx_loss_to_enh", .(comparison, base, after, change)])

# 37i.2  Keep a transcript even if it fails the half-width requirement ------
# Preserve the full list and report which rows contribute to each method.
# The Etv1 gain panel supplies no day-8 values. Its attempted comparison
# is isolated in historical/section_37i1_missing_day.R.
published <- checks <- eligible <- list()
for (mask in names(settings)) {
    studies <- settings[[mask]]
    for (panel in sort(unique(genes$group))) {
        loci <- genes[group == panel]
        perturbation <- if (panel == "brd4_loss") "Brd4" else "Etv1"
        for (day in c(8L, 14L)) {
            if (panel == "etv1_gain" && day == 8L) {
                stopifnot(all(is.na(loci$ctrl8)), all(is.na(loci$kd8)))
                cat(panel, nrow(loci), "rows with no published day-8 reference\n")
                next
            }
            pair <- comparisons[comparison == paste0(perturbation, "d", day)]
            before <- network_table(out, studies[match(pair$reference, maps)], pair$reference)
            after <- network_table(out, studies[match(pair$numerator, maps)], pair$numerator)
            if (mask == "common") stopifnot(identical(before[, 1:3], after[, 1:3]))
            a <- locus_scores(before, loci)
            b <- locus_scores(after, loci)
            ctrl <- loci[[paste0("ctrl", day)]]
            kd <- loci[[paste0("kd", day)]]
            id <- paste(mask, panel, day)
            published[[id]] <- data.table(tx = loci$tx, name = loci$name, mask, group = panel, day,
                    reference = pair$reference, knockdown = pair$numerator, orig_ctrl = ctrl, orig_KD = kd,
                    ctrl_oe = a$balanced_oe_enh, KD_oe = b$balanced_oe_enh,
                    ctrl_pref = a$balanced_preference_enh, KD_pref = b$balanced_preference_enh,
                    ctrl_support = a$support, KD_support = b$support)
            for (method in methods) {
                x <- a[[method]]
                y <- b[[method]]
                take <- which(x > 0 & y > 0 & ctrl > 0 & kd > 0 &
                              a$support >= minimum_support & b$support >= minimum_support)
                eligible[[paste(id, method)]] <- data.table(mask, group = panel, day, score = method,
                         tx = loci$tx, source_row = loci$source_row, included = seq_len(nrow(loci)) %in% take)
                from_sheet <- list(ctrl = ctrl[take], KD = kd[take], change = log2(kd[take] / ctrl[take]))
                from_map <- list(ctrl = x[take], KD = y[take], change = log2(y[take] / x[take]))
                for (quantity in names(from_sheet)) {
                    checks[[paste(id, method, quantity)]] <- cbind(
                        data.table(mask, group = panel, day, score = method, quantity,
                                   reference = pair$reference, knockdown = pair$numerator),
                        score_correlation(from_sheet[[quantity]], from_map[[quantity]]))
                }
            }
        }
    }
}
results <- rbindlist(checks)
print(results[score == "balanced_oe_enh" & quantity == "change", .(mask, group, day, n, rho)])
write_precise(results, file.path(out, "transcript_checks.tsv"))
write_precise(rbindlist(published), file.path(out, "transcript_scores.tsv.gz"))
write_precise(seven, file.path(out, "public_seven.tsv.gz"))
fwrite(rbindlist(eligible), file.path(out, "transcript_eligibility.tsv.gz"), sep = "\t")
cat("Saved all six map comparisons and every eligible transcript score in", out, "\n")
