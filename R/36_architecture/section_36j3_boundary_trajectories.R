# 36_architecture/section_36j3_boundary_trajectories.R
# Does the printed or the inferred assignment predict independent bulk insulation?
# Unit  a measured candidate boundary and a library-specific slope
# Inputs  36j1 two S6 assignments and 36j2 central and local insulation
# Outputs  36_architecture/tables/{boundary_effects.tsv,boundary_projections.tsv,
#          recovered_effects.tsv,boundary_local*.tsv,boundary_concurrent.tsv,
#          boundary_changes.tsv,boundary_membership.rds}
# Working directory  research/R. Rscript 36_architecture/section_36j3_boundary_trajectories.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/boundaries.R")
source("36_architecture/contrast_statistics.R")
setDTthreads(1L)
out <- "36_architecture/tables"
s6 <- readRDS(file.path(out, "s6.rds"))
libraries <- fread(file.path(out, "libraries.tsv"))$id
reassigned <- stage_probabilities(s6, TRUE)
printed <- stage_probabilities(s6, FALSE)
keys <- c("chrom","start","end")
stages <- paste0("S", 1:5)
labels <- list(mature = c("S2","S4"), life = c("S1","S5"))

# 36j3.1  Replace only the S6 attachment, never select on a lab contrast --
# For the central replay the historical analysis reopened the Hi-C
# scores before correcting their probability assignments. Its local
# sensitivity instead reopened the corrected S6 table. Preserve both
# eleven-digit boundaries explicitly.
central_results <- local_results <- samples <- concurrent <- membership <- list()
for (scheme in c("ice","raw")) {
    maps <- readRDS(file.path(out, paste0("insulation_", scheme, ".rds")))
    historical <- maps$candidates
    revised <- merge(after_export(historical[, !stages, with = FALSE]), reassigned[, c(keys, stages), with = FALSE],
                     by = keys, sort = FALSE)
    for (inferred in c(FALSE, TRUE)) {
        table <- if (inferred) revised else historical
        assignment <- if (inferred) "reassigned" else "printed"
        label_source <- if (inferred) after_export(reassigned) else printed
        near <- merge(maps$local, label_source[, c(keys, stages), with = FALSE], by = keys, sort = FALSE)
        for (k in c(4L,8L,16L)) {
            fields <- paste0("w", k, "_", libraries)
            supported <- table[complete.cases(table[, ..fields])]
            y <- as.matrix(supported[, ..fields])
            name <- paste(scheme, assignment, k)
            membership[[paste(name, "central")]] <- supported[, ..keys]

            # 36j3.2  Standardize changes over measured positions only ---
            # Compare S4−S2 or S5−S1. Conditioning on midpoint and its
            # square distinguishes change from the overall boundary level.
            for (axis in names(labels)) {
                pair <- labels[[axis]]
                x <- rank_scale(supported[[pair[2]]] - supported[[pair[1]]])
                base <- rank_scale(supported[[pair[2]]] + supported[[pair[1]]])
                chromosomes <- model.matrix(~ factor(chrom, levels = sort(unique(chrom),method = "radix")),
                                            data = supported)[, -1L, drop = FALSE]
                adjustments <- list(none = NULL, base = cbind(base, base^2, chromosomes))
                for (cov in names(adjustments)) {
                    fit <- hic_projection(x, y, supported$chrom, adjustments[[cov]], spatial = TRUE,
                                          subset_rows = !inferred, tied_design = TRUE)
                    row <- data.table(assignment, scheme, k, axis, cov)
                    central_results[[length(central_results)+1L]] <- cbind(fit$contrasts, row)
                    library_values <- as.data.table(as.list(setNames(fit$slopes, libraries)))
                    samples[[length(samples)+1L]] <- cbind(row, library_values)
                }
            }

            # 36j3.3  Compare the candidate with both neighboring windows --
            # The delta and mean of the normal S2 and S4 probabilities
            # are separate predictors here. Use the same PC1 mask as above.
            local <- near[complete.cases(near[, ..fields])]
            values <- as.matrix(local[, ..fields])
            membership[[paste(name, "local")]] <- local[, ..keys]
            predictors <- local[, .(delta = S4 - S2, mean = (S2 + S4) / 2)]
            for (axis in names(predictors)) {
                fit <- hic_projection(rank_scale(predictors[[axis]]), values, local$chrom, spatial = TRUE)
                # Both local tests use a standard-deviation unit with no
                # adjustment. Retain the numerical SD as a separate check.
                fit$contrasts[, measured_sd := x_sd]
                stopifnot(max(abs(fit$contrasts$measured_sd - 1)) < 1e-14)
                fit$contrasts[, x_sd := 1]
                local_results[[length(local_results)+1L]] <- cbind(fit$contrasts,
                                                   assignment = assignment, axis = axis, mode = scheme, k = k)
            }
            level <- function(y, d, score) {
                data.table(assignment, scheme, k, score, n = nrow(d),
                     P13 = cor(rowMeans(y[, 1:3]), d$S2), adult = cor(rowMeans(y[, 7:9]), d$S4))
            }
            concurrent[[name]] <- rbind(level(y, supported, "central"), level(values, local, "local"))
            cat(name, nrow(supported), "central and", nrow(local), "local\n")
        }
    }
}

# 36j3.4  Preserve the erroneous estimates only as a diagnostic ----------
# The historical source called an unadjusted calculation "none" before
# reassignment and "plain" after. Use matching labels for direct comparison.
all <- rbindlist(central_results)
old <- all[assignment == "printed", !"assignment"]
new <- all[assignment == "reassigned", !"assignment"]
changed <- merge(old, new, by = c("scheme","k","axis","cov","contrast"),
                 suffixes = c("_printed","_inferred"))
changed[, `:=`(sign_change = sign(estimate_printed) != sign(estimate_inferred),
     interval_change = (lo_printed > 0 | hi_printed < 0) != (lo_inferred > 0 | hi_inferred < 0))]
print(changed[scheme == "ice" & axis == "mature" & cov == "none" & contrast == "controlAge",
              .(k, n_printed, n_inferred, pearson_printed, pearson_inferred, estimate_inferred)])
new[cov == "none", cov := "plain"]
setnames(new, "cov", "model")
local <- rbindlist(local_results)
by_library <- rbindlist(samples)
write_precise(old, file.path(out, "boundary_effects.tsv"))
write_precise(new, file.path(out, "recovered_effects.tsv"))
write_precise(by_library[assignment == "printed", !"assignment"], file.path(out, "boundary_projections.tsv"))
write_precise(by_library[assignment == "reassigned", !"assignment"], file.path(out, "recovered_projections.tsv"))
write_precise(local[assignment == "printed", !"assignment"], file.path(out, "boundary_local.tsv"))
write_precise(local[assignment == "reassigned", !"assignment"], file.path(out, "boundary_local_reassigned.tsv"))
write_precise(rbindlist(concurrent), file.path(out, "boundary_concurrent.tsv"))
write_precise(changed, file.path(out, "boundary_changes.tsv"))
saveRDS(membership, file.path(out, "boundary_membership.rds"))
cat("Saved both assignments and local and central comparisons in", out, "\n")
