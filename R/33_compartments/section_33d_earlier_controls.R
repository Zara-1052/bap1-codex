# 33_compartments/section_33d_earlier_controls.R
# Did the genotype contrast change with age at the earlier adult-marked loci?
# Unit  a 25 kb bin for selection, a Hi-C library for the interaction test
# Inputs  31b ordered HOMER library values and 33a control H3K27me3 coverage
# Outputs  33_compartments/tables/prior_pc1* and prior_switch*
# Working directory  research/R. Rscript 33_compartments/section_33d_earlier_controls.R

suppressPackageStartupMessages(library(data.table))
source("32_promoters/contact_intervals.R")
source("33_compartments/trajectory_measures.R")
source("shared/formats.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "33_compartments/tables"
bins <- readRDS(file.path(out, "pc1_bins.rds"))
# Keep the original P13 worksheet order for the locus bootstrap.
ordered <- homer_samples("P13")[, ..bed_keys]
index <- bins[ordered, on = bed_keys, which = TRUE]
d <- bins[index[!is.na(index)]]
stopifnot(nrow(d) == nrow(bins))
pc <- as.matrix(d[, ..pc_fields])

# 33d.1  Reconstruct the earlier population before the both-age filter -----
# Use adult peaks only, without filtering on the common mask. The
# older class definition reserved adult control 3 for a locus scatter.
loci <- d[, .(chrom, start, end, p_c1 = P13_ctrl_M1, p_c2 = P13_ctrl_M2, p_c3 = P13_ctrl_M3,
            p_m1 = P13_mut_M1, p_m2 = P13_mut_M2, p_m3 = P13_mut_M3,
            a_c1 = adult_ctrl_M1, a_c2 = adult_ctrl_M2, a_c3 = adult_ctrl_M3,
            a_m1 = adult_mut_M1, a_m2 = adult_mut_M2, a_m3 = adult_mut_M3,
            wt_p = P13_ctrl, ko_p = P13_mut, dP13 = P13_change,
            wt_a = adult_ctrl, ko_a = adult_mut, dAdult = adult_change, DiD = did,
            A_at_P13 = P13_ctrl > 0, Bdepth_adult_indep = (adult_ctrl_M1 + adult_ctrl_M2) / 2,
            dAdult_ho = adult_mut - adult_ctrl_M3, k27me3 = adult_me3_bp > 0)]
marked <- loci$k27me3
early_A <- loci$A_at_P13
adult <- loci$Bdepth_adult_indep
classes <- list("all K27me3 peaks" = marked,
                "A@P13 → B@adult switchers" = marked & early_A & adult < 0,
                "deep-B@adult (K27me3)" = marked & adult < -.6,
                "shallow-B@adult (K27me3)" = marked & adult >= -.3 & adult < -.05,
                "stable-A (K27me3)" = marked & early_A & adult > .3)
saveRDS(loci, file.path(out, "prior_pc1.rds"))
print(loci[classes[[2]]][1])

# 33d.2  Distinguish the scatter baseline from the actual test -------------
# Although the scatter compares mutants with control 3, the lab class
# table averages all three controls, including the two used to select B.
# Show both calculations and retain the originals' Welch intervals only
# for the three-library design. One held-out control has no variance estimate.
class_test <- function(take) {
    all_means <- colMeans(pc[take, , drop = FALSE])
    result <- pc_interaction(all_means)
    cbind(data.table(n_loci = sum(take)), result[, .(eff_P13 = early_shift, eff_adult = adult_shift,
             DiD = interaction, se, t, df = welch_df, p, ci_low, ci_high)],
          data.table(adult_held = mean(loci$dAdult_ho[take]),
                     DiD_adult_held = mean(loci$dAdult_ho[take] - loci$dP13[take])))
}
original <- rbindlist(lapply(classes, class_test), idcol = "cls")
print(original)
write_precise(original, file.path(out, "prior_pc1_interaction.tsv"))

# 33d.3  Reproduce the alternative recheck based on medians of locus effects
# Start with the same controls for assignment and measurement, then leave
# out the same library number at each age. These are different estimands
# from the interaction between groups of library means above.
naive <- marked & loci$wt_p > 0 & loci$wt_a < 0
did <- loci$DiD[naive]
rng <- reticulate::import("numpy", convert = FALSE)$random$default_rng(0L)
positions <- array_from_file(rng$choice(length(did), size = reticulate::tuple(2000L, length(did)), replace = TRUE)) + 1L
draws <- apply(positions, 1L, function(rows) median(did[rows]))
limits <- quantile(draws, c(.025, .975))
reference <- data.table(scheme = "naive", n = length(did), did = median(did),
                        ci_lo = limits[1], ci_hi = limits[2], ko_p = NA_real_, ko_a = NA_real_)
write_precise(data.table(draw = seq_along(draws), median = draws), file.path(out, "prior_switch_resampling.tsv"))

# A control chosen for measurement contributes to neither age's selection.
# Save all nine assignments, including the three older paired rotations.
holdout <- function(early_id, adult_id) {
    p <- setdiff(1:3, early_id)
    a <- setdiff(1:3, adult_id) + 6L
    call_p <- (pc[, p[1]] + pc[, p[2]]) / 2
    call_a <- (pc[, a[1]] + pc[, a[2]]) / 2
    early <- loci$ko_p - pc[, early_id]
    adult <- loci$ko_a - pc[, 6L + adult_id]
    take <- marked & call_p > 0 & call_a < 0
    data.table(early_id, adult_id, row = which(take), chrom = loci$chrom[take], start = loci$start[take],
               P13_select = call_p[take], adult_select = call_a[take],
               early_shift = early[take], adult_shift = adult[take], interaction = adult[take] - early[take])
}
held <- rbindlist(lapply(1:3, function(p) rbindlist(lapply(1:3, function(a) holdout(p, a)))))
summary <- held[, .(n = .N, ko_p = median(early_shift), ko_a = median(adult_shift),
                    did = median(interaction), mean_interaction = mean(interaction)),
                by = .(early_id, adult_id)]
paired <- summary[early_id == adult_id, .(scheme = paste0("heldout_r", early_id),
                                        n, did, ci_lo = NA_real_, ci_hi = NA_real_, ko_p, ko_a)]
print(summary)
print(rbind(reference, paired))
write_precise(rbind(reference, paired), file.path(out, "prior_switch_recheck.tsv"))
write_precise(summary, file.path(out, "prior_switch_rotations.tsv"))
saveRDS(list(naive = which(naive), held = held, classes = lapply(classes, which)),
        file.path(out, "prior_switch_indices.rds"))
cat("Saved original estimates and all separate-library comparisons in", out, "\n")
