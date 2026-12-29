# 37_nuclear/section_37l2_panel_effects.R
# Does the mutant effect differ between independently defined panels?
# Unit  a chromatin library or evoC pool, retaining all loci within each group
# Inputs  37l1 membership, joined measurements and sample metadata
# Outputs  37_nuclear/tables/phenotype_{libraries,effects}.tsv.gz
# Working directory  research/R. Rscript 37_nuclear/section_37l2_panel_effects.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("37_nuclear/assay_design.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
measured <- readRDS(file.path(out, "matched_profiles.rds"))
labels <- readRDS(file.path(out, "locus_membership.rds"))
tracks <- nuclear_tracks()
pools <- dna_pools()
minimum_cpg <- 3L
pairs <- data.table(first = c("etv_loss","loss_no_TSS","loss_no_domain","enh","strong","weak","strong",
                              "ac_long","enh_lab","lab","enh"),
                    second = c("etv_gain","gain_no_TSS","gain_no_domain","gene","NC","NC","weak",
                               "ac_short","enh_other","gene","hgd"))

# 37l2.1  Summarize each library before subtracting any genotypes ----------
# DNA comparisons require at least three common CpGs at a locus. Signal
# uses all eligible loci. Share is a ratio of panel means within the pool.
protein <- as.matrix(measured[, tracks$track, with = FALSE])
dna <- dna_percent(as.data.frame(measured), pools)
stopifnot(max(dna$sum, na.rm = TRUE) < 100.2)
panel_measurements <- function(include) {
    supported <- include & measured$ncg >= minimum_cpg
    mc <- colMeans(dna$mc[supported, ])
    hmc <- colMeans(dna$hmc[supported, ])
    signal <- colMeans(protein[include, ])
    stopifnot(all(is.finite(mc)), all(is.finite(hmc)), all(signal > 0))
    list(signal = signal, log = colMeans(log2(protein[include, ] + .25)), n = sum(include),
         dna = list(mc = mc, hmc = hmc, sum = mc + hmc, share = 100 * hmc / (mc + hmc)),
         n_dna = sum(supported))
}
loss <- panel_measurements(labels$etv_loss)
gain <- panel_measurements(labels$etv_gain)
print(data.table(track = tracks$track, log2_loss = log2(loss$signal),
                 log2_gain = log2(gain$signal), difference = log2(loss$signal) - log2(gain$signal))[1:8])
means <- lapply(labels, panel_measurements)
libraries <- rbindlist(lapply(names(means), function(panel) {
    x <- means[[panel]]
    protein_rows <- data.table(tracks[c("track", "stage", "mark", "condition", "batch")],
                               panel, n = x$n, value = x$signal, log_value = x$log)
    dna_rows <- rbindlist(lapply(names(x$dna), function(mark) {
        data.table(track = pools$sample_id, stage = pools$stage, condition = pools$condition,
                   batch = as.character(pools$batch), mark, panel, n = x$n_dna, value = x$dna[[mark]])
    }))
    rbind(protein_rows, dna_rows, fill = TRUE)
}))
write_precise(libraries, file.path(out, "phenotype_libraries.tsv.gz"))

# 37l2.2  For a pair subtract the low panel before fitting the genotype ----
# Contrast of log2 means and contrast of mean log2(signal + .25) assign
# different influence to the strongest loci. The DNA scale is percentage
# points, except for the share which is percent of the classified sum.
comparisons <- rbind(data.table(first = names(labels), second = "none"), pairs)
results <- list()
for (i in seq_len(nrow(comparisons))) {
    first <- comparisons$first[i]
    second <- comparisons$second[i]
    a <- means[[first]]
    b <- means[[second]]
    for (method in c("signal", "log")) {
        value <- if (method == "signal") log2(a$signal) else a$log
        if (!is.null(b)) value <- value - if (method == "signal") log2(b$signal) else b$log
        tag <- data.table(group1 = first, group0 = second, n1 = a$n, n0 = if (is.null(b)) 0L else b$n, method)
        results[[length(results) + 1L]] <- cbind(tag, chromatin_test(value, tracks))
    }
    for (mark in names(a$dna)) {
        value <- a$dna[[mark]]
        if (!is.null(b)) value <- value - b$dna[[mark]]
        tag <- data.table(group1 = first, group0 = second, n1 = a$n_dna,
                          n0 = if (is.null(b)) 0L else b$n_dna, method = "mean", mark)
        results[[length(results) + 1L]] <- cbind(tag, dna_test(value, pools))
    }
}
effects <- rbindlist(results, fill = TRUE)
print(effects[group1 == "etv_loss" & group0 == "etv_gain" & age == "adult" & method != "log",
              .(mark, method, n1, n0, delta, lo, hi, p_perm)])
write_precise(effects, file.path(out, "phenotype_effects.tsv.gz"))
cat("Saved panel estimates, sample counts and allocation checks in", out, "\n")
