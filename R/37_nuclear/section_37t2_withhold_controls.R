# 37_nuclear/section_37t2_withhold_controls.R
# Do conditional timing effects persist when matching on separate Bap1 controls?
# Unit  a held-out control or mutant library, under four overlapping splits
# Inputs  37r2 reference labels, 37s1 controls, 37t1 arms and measured Bap1 tracks
# Outputs  37_nuclear/tables/temporal_split_{effects,libraries,balance}.tsv.gz,
#          temporal_split_summary.tsv and temporal_split_weights.rds
# Working directory  research/R. Rscript 37_nuclear/section_37t2_withhold_controls.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/history_overlap.R")
source("37_nuclear/heldout_libraries.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
table <- fread(file.path(out, "temporal_split_samples.tsv"), colClasses = c(batch = "character"))
tracks <- nuclear_tracks()
pools <- dna_pools()
measurements <- matched_input(out, tracks, printed = TRUE)
groups <- readRDS(file.path(out, "normal_lineage_groups.rds"))
rankings <- c(Frank = "Zhao", Zhao = "Frank")
splits <- data.table(chromatin = c(0L, 0L, 1L, 1L), DNA = c(0L, 1L, 0L, 1L))
weight_rows <- balances <- libraries <- estimates <- fits <- list()

for (target in names(rankings)) {
    other <- rankings[[target]]
    assignment <- groups[reference == target & rule == paste0("given_", other)]
    stopifnot(all(assignment$source_index == measurements$sites$source_index))
    use <- which(assignment$value != 0)
    selected <- assignment$value[use] > 0
    x <- measurements$sites[use]
    protein <- measurements$signal[use, , drop = FALSE]
    dna <- lapply(measurements$dna, function(m) m[use, , drop = FALSE])
    normal <- history_terms(target)$all_measured
    for (i in seq_len(nrow(splits))) {
        chrom_half <- splits$chromatin[i]
        dna_half <- splits$DNA[i]
        # 37t2.1  Match on the selected controls in one or both modalities
        baseline <- baseline_terms(x, protein, dna, table, chrom_half, dna_half)
        z <- baseline$data
        both <- c(baseline$chromatin, baseline$dna)
        terms <- list(external = character(), study_chromatin = baseline$chromatin,
                      study_CG = baseline$dna, study_both = both)
        for (model in names(terms)) {
            fit <- history_weights(z, selected, c(normal, terms[[model]]))
            a <- fit$a
            b <- fit$b
            tag <- data.table(target, c = chrom_half, h = dna_half, model,
                              ess_high = 1 / sum(a^2), ess_low = 1 / sum(b^2), error = fit$imbalance)
            id <- paste(target, chrom_half, dna_half, model)
            fits[[id]] <- fit[c("coefficients", "gradient", "iterations")]
            weight_rows[[id]] <- cbind(x[, .(chrom, source_index, center)], high = a, low = b, tag)
            balances[[id]] <- rbindlist(lapply(c(normal, both, target, other), function(key) {
                v <- z[[key]]
                delta <- sum((a - b) * v)
                cbind(tag, data.table(quantity = key, difference = delta,
                                     standardized = delta / sqrt(mean((v - mean(v))^2))))
            }))

            # 37t2.2  Evaluate only libraries from the complementary arms
            held <- heldout_measurements(table, pools, protein, dna, a, b, chrom_half, dna_half)
            used_in_model <- c(table[arm == chrom_half & condition == "ctrl", track],
                               pools$sample_id[c(1L, 3L, 9L, 11L) + dna_half])
            stopifnot(!any(used_in_model %in% held$track))
            libraries[[id]] <- cbind(held, tag)
            values <- held[, .(control = mean(measurement[condition == "ctrl"]),
                               mutant = mean(measurement[condition == "mut"])), by = .(stage, mark, method)]
            values[, delta := mutant - control]
            estimates[[id]] <- cbind(tag, values)
            print(tag)
        }
    }
}

# 37t2.3  Preserve the full range across splits. They share observations,
# so the four estimates do not represent four new independent replicates.
effects <- rbindlist(estimates)
result <- effects[, .(ess_high = min(ess_high), ess_low = min(ess_low), control = mean(control),
                      delta = mean(delta), min_split = min(delta), max_split = max(delta)),
                  by = .(target, model, stage, mark, method)]
print(result[stage == "adult" & mark %in% c("ac", "core_sum", "focal_hmc") & method != "average_log"])
saveRDS(rbindlist(weight_rows), file.path(out, "temporal_split_weights.rds"))
saveRDS(fits, file.path(out, "temporal_split_models.rds"))
write_precise(effects, file.path(out, "temporal_split_effects.tsv.gz"))
write_precise(effects, file.path(out, "temporal_split_effects_10g.tsv.gz"), digits = 10L)
write_precise(rbindlist(libraries), file.path(out, "temporal_split_libraries.tsv.gz"))
write_precise(rbindlist(balances), file.path(out, "temporal_split_balance.tsv.gz"))
write_precise(result, file.path(out, "temporal_split_summary.tsv"))
cat("Saved held-out lab comparisons and effective support in", out, "\n")
