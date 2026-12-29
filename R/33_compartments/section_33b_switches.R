# 33_compartments/section_33b_switches.R
# How many marked 25 kb switches contribute to a displayed 100 kb locus?
# Unit  a switch bin or a 100 kb parent with at least one marked switch
# Inputs  33a joint profiles, original Figure 4I master table and present-day 4H table
# Outputs  33_compartments/tables/{original_loci_check.tsv.gz,original_trajectories.tsv,
#          exact_trajectories.tsv,switch_correlations.tsv}
# Working directory  research/R. Rscript 33_compartments/section_33b_switches.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/formats.R")
setDTthreads(1L)
out <- "33_compartments/tables"
bins <- readRDS(file.path(out, "pc1_bins.rds"))
ticks <- fread(file.path(out, "exact_signs.tsv.gz"))
paper <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/cool/paper/Figure4_development/results")
panel_h <- fread(file.path(paper, "F4H_k27me3_bothage_flip.csv"))
# Panel I is preserved verbatim in the companion archive. Retain the
# original decimal decoder to keep its near-equal ranks unchanged.
pd <- reticulate::import("pandas", convert = FALSE)
panel_i <- as.data.table(reticulate::py_to_r(pd$read_csv("../investigations/contacts/source/panel_I_original.csv")))

# 33b.1  Use the original inclusive assignments, then collapse switch bins
# by their parent interval. Each qualifying bin contributes once to the
# mean of a parent, even when domains contain multiple candidate genes.
marked <- bins[both_old == TRUE]
stopifnot(!anyDuplicated(panel_h, by = c("chrom", "start")))
comparison <- merge(marked, panel_h, by = c("chrom", "start"), all = TRUE)
unmatched <- comparison[is.na(flip) | is.na(flip_AtoB)]
if (nrow(unmatched)) { print(unmatched[1]); stop("Panel H changed membership") }
stopifnot(all(comparison$flip == comparison$flip_AtoB),
          max(abs(comparison$P13_ctrl - comparison$p13_WT)) < 1e-10,
          max(abs(comparison$adult_ctrl - comparison$adult_WT)) < 1e-10)
switches <- marked[flip == TRUE]
# The original grouped mean uses compensated summation in bin order.
group_mean <- function(values) {
    total <- compensation <- 0
    for (v in values) {
        difference <- v - compensation
        updated <- total + difference
        compensation <- (updated - total) - difference
        total <- updated
    }
    total / length(values)
}
parents <- switches[, .(dpc = group_mean(adult_change), early = group_mean(P13_change),
            early_ctrl = group_mean(P13_ctrl), adult_ctrl = group_mean(adult_ctrl),
            adult_mut = group_mean(adult_mut), n_flip = .N, shared = mean(shared)), by = .(chrom, b100)]
stopifnot(!anyDuplicated(panel_i, by = c("chrom", "b100")))
joined <- merge(panel_i, parents, by = c("chrom", "b100"), all = TRUE)
stopifnot(nrow(joined) == nrow(parents), all(abs(joined$dpc - joined$dPC1_KO) < 1e-10))
reconstructed <- with(joined, ifelse(dpc > .2, "held", ifelse(dpc < 0, "flips", "mid")))
print(table(joined$grp, reconstructed))
stopifnot(all(joined$grp == reconstructed))
write_precise(joined, file.path(out, "original_loci_check.tsv.gz"))
print(joined[, .(records = .N, RNA_rows = sum(!is.na(log2FoldChange)),
                 genes = uniqueN(gene[!is.na(log2FoldChange)]))])

# 33b.2  RNA-linked parent rows are repeated measures of some genes.
# These rank correlations describe the displayed values at each parent.
assays <- c("log2FoldChange", "dTransA_KO", "dK27ac", "dK27me3", "dK119ub")
correlations <- rbindlist(lapply(assays, function(key) {
    valid <- is.finite(joined[[key]]) & is.finite(joined$dpc)
    rho <- cor(joined$dpc[valid], joined[[key]][valid], method = "spearman")
    df <- sum(valid) - 2L
    data.table(field = key, n = sum(valid), rho, p = 2 * pt(-abs(rho) * sqrt(df / (1 - rho^2)), df))
}))
print(correlations)
write_precise(correlations, file.path(out, "switch_correlations.tsv"))

# 33b.3  What changes if marks must occupy the same bases? ----------------
# A second pass uses integer signs for boundary decisions. Keep the
# unrounded PC1 values for all reported averages in both versions.
trajectory_counts <- function(d, early, adult, held, in_A) {
    windows <- list(original = d$both_old, half_open = d$both, clean = d$both & d$clean,
                    overlap = d$shared & d$clean, different_intervals = d$both & !d$shared & d$clean,
                    unmarked = d$never & d$clean, all_usable = d$clean)
    states <- list(AB = early > 0 & adult < 0, BA = early < 0 & adult > 0,
                   AA = early > 0 & adult > 0, BB = early < 0 & adult < 0)
    summaries <- list()
    for (name in names(windows)) {
        for (state in names(states)) {
            use <- which(windows[[name]] & states[[state]])
            x <- d[use]
            summaries[[paste(name, state)]] <- data.table(group = name, trajectory = state,
                candidate_bins = sum(windows[[name]]), n_bins = length(use),
                n_100kb = uniqueN(x, by = c("chrom", "b100")), n_5Mb = uniqueN(x$block),
                n_shared_bp = sum(x$shared), n_dpc_over_0.2 = sum(held[use]),
                n_mutant_A = sum(in_A[use]), n_mutant_A_and_dpc_over_0.2 = sum(held[use] & in_A[use]),
                early_control = mean(x$P13_ctrl), early_mutant = mean(x$P13_mut), adult_control = mean(x$adult_ctrl),
                adult_mutant = mean(x$adult_mut), early_shift = mean(x$P13_change), adult_shift = mean(x$adult_change),
                interaction = mean(x$did), median_interaction = median(x$did))
        }
    }
    rbindlist(summaries)
}
historical <- trajectory_counts(bins, bins$P13_ctrl, bins$adult_ctrl, bins$held, bins$in_A)
exact <- trajectory_counts(bins, ticks$early, ticks$adult, ticks$held, ticks$in_A)
print(historical[trajectory == "AB"])
write_precise(historical, file.path(out, "original_trajectories.tsv"))
write_precise(exact, file.path(out, "exact_trajectories.tsv"))
cat("Saved switch counts and original 100 kb group checks in", out, "\n")
