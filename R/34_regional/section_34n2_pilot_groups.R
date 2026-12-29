# 34_regional/section_34n2_pilot_groups.R
# Do the pilot assays agree about changes at the two extremes of the grid?
# Unit  one 25 kb region, with shared sites defined separately for each pair
# Inputs  34f measurements and 34n1 site-matched changes for 19 chromosomes
# Outputs  34_regional/tables/pilot_{tests,membership}.rds, pilot_marked_AB.tsv.gz,
#          pilot_{contrasts,groups,grid,pair_summary}.tsv
# Working directory  research/R. Rscript 34_regional/section_34n2_pilot_groups.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/axis_grid.R")
source("34_regional/pilot_pairs.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "34_regional/tables"
chromosomes <- paste0("chr", 1:19)
d <- regional_bins(out)
grid <- axis_grid(d)
grid[, kq := quantile_bins(k36me2, 5L, FALSE)]
pilot <- rbindlist(lapply(chromosomes, function(ch) {
    readRDS(file.path(out, "pilot25", paste0(ch, ".rds")))
}))
keys <- c("chrom","start")
stopifnot(!anyDuplicated(grid, by = keys), !anyDuplicated(pilot, by = keys))
outside <- pilot[!grid, on = keys, .(chrom,start)]
z <- pilot[grid, on = keys]
stopifnot(nrow(z) == nrow(grid), !anyNA(z$wgc_n_pool), nrow(outside) + nrow(z) == nrow(pilot))
cat(nrow(z), "eligible bins and", nrow(outside), "outside the common grid\n")

# 34n2.1  Distinguish broad shifts, corner comparisons and switching bins --
# The signs in each pair specify the high and low sides of the contrast.
# Within switching bins, 'held' comes from the original adult threshold.
# 'Marked' requires H3K27me3 in controls at both ages.
high_u <- z$uq == 5L
low_u <- z$uq == 1L
high_p <- z$pq == 5L
low_p <- z$pq == 1L
marked <- z$both & z$flip
unmarked <- z$never & z$flip
strict <- marked & z$ncg >= 100L
contrasts <- list(
    U = list(high_u, low_u), P = list(high_p, low_p), K = list(z$kq == 5L, z$kq == 1L),
    U_given_P1 = list(high_u & low_p, low_u & low_p),
    U_given_P5 = list(high_u & high_p, low_u & high_p),
    P_given_U1 = list(low_u & high_p, low_u & low_p),
    P_given_U5 = list(high_u & high_p, high_u & low_p),
    marked_H_vs_rest = list(marked & z$held, marked & !z$held),
    unmarked_H_vs_rest = list(unmarked & z$held, unmarked & !z$held),
    marked_H_vs_rest_strict = list(strict & z$held, strict & !z$held))
groups <- list(all = rep(TRUE, nrow(z)), U1_P1 = low_u & low_p, U1_P5 = low_u & high_p,
               U5_P1 = high_u & low_p, U5_P5 = high_u & high_p,
               marked_H = marked & z$held, marked_rest = marked & !z$held)
stopifnot(all(vapply(contrasts, function(x) !any(x[[1]] & x[[2]]), TRUE)))
saveRDS(list(keys = z[, ..keys], outside = outside, contrasts = contrasts, groups = groups),
        file.path(out,"pilot_membership.rds"))

# 34n2.2  Compare equal weight per bin with equal weight per site ---------
# WGBS support sets the denominator for the corresponding evoC estimate.
# For each non-CG assay use only its own calls, matched between mice.
side_means <- function(delta, sites, use) {
    stopifnot(any(use), all(is.finite(delta[use])), all(sites[use] > 0L))
    list(n_bins = sum(use), n_sites = sum(sites[use]),
         mean = mean(delta[use]), weighted = weighted.mean(delta[use], sites[use]))
}
# The first pooled comparison requires one jointly observed CpG per bin.
print(side_means(z$wgc_delta_pool, z$wgc_n_pool, high_u & z$wgc_n_pool > 0L))
print(side_means(z$wgc_delta_pool, z$wgc_n_pool, low_u & z$wgc_n_pool > 0L))

# Repeat on the four overlapping mouse pairs, pooled observations and
# the more restrictive subset with coverage in all four animals.
effects <- by_group <- list()
extra <- c(paste0("emseq_", names(pilot_contexts)), paste0("wgbs_", names(pilot_contexts)))
for (pair in c(pair_names, "pool", "common")) {
    assays <- c("wgc", "evc", if (pair %in% pair_names) extra)
    thresholds <- if (pair == "common") 1L else c(1L,5L)
    for (assay in assays) {
        count_track <- if (assay == "evc") "wgc" else assay
        n <- z[[paste0(count_track, "_n_", pair)]]
        delta <- z[[paste0(assay, "_delta_", pair)]]
        stopifnot(identical(is.finite(delta), n > 0L))
        for (minimum in thresholds) for (test in names(contrasts)) {
            arms <- contrasts[[test]]
            one <- side_means(delta, n, arms[[1]] & n >= minimum)
            two <- side_means(delta, n, arms[[2]] & n >= minimum)
            effects[[paste(pair,assay,minimum,test)]] <- data.table(
                contrast = test, min_shared = minimum, sample = pair, assay,
                n_bins1 = one$n_bins, n_sites1 = one$n_sites, mean1 = one$mean, weighted1 = one$weighted,
                n_bins2 = two$n_bins, n_sites2 = two$n_sites, mean2 = two$mean, weighted2 = two$weighted,
                delta = one$mean - two$mean, weighted_delta = one$weighted - two$weighted)
        }
        for (group in names(groups)) {
            levels <- side_means(delta, n, groups[[group]] & n > 0L)
            by_group[[paste(pair,assay,group)]] <- data.table(group, sample = pair, assay, as.data.table(levels))
        }
    }
    cat(pair, length(assays), "measurements\n")
}
table <- rbindlist(effects)
print(table[min_shared == 1L & assay == "wgc" & contrast %in% c("U","P","K","marked_H_vs_rest"),
            .(sample, contrast, n_bins1, n_bins2, delta, weighted_delta)])
write_precise(table, file.path(out,"pilot_contrasts.tsv"))
write_precise(rbindlist(by_group), file.path(out,"pilot_groups.tsv"))
# These ranges describe overlapping comparisons. They are not confidence intervals.
summary <- table[min_shared == 1L & sample %in% pair_names,
                 .(pairs = .N, mean = mean(delta), min = min(delta), max = max(delta)), by = .(contrast,assay)]
print(summary[contrast == "U"])
write_precise(summary, file.path(out,"pilot_pair_summary.tsv"))

# 34n2.3  Build the per-bin comparison used for matching -----------------
# A non-CG average needs measurements from every one of the four pairs.
# A missing pair remains missing. The site denominator can vary by pair.
compact <- z[, .(chrom,start,end,uq,pq,kq,both,flip,held,ncg,U,PC,k36me2,total,hmc,fraction,
                 wgc_delta_pool,wgc_n_pool,evc_delta_pool,wgc_delta_common,wgc_n_common,evc_delta_common)]
for (method in c("wgbs","emseq")) for (context in names(pilot_contexts)) {
    label <- paste(method,context,sep = "_")
    fields <- paste0(label, "_delta_", pair_names)
    compact[, (label) := Reduce("+", z[, ..fields]) / length(pair_names)]
}
saveRDS(compact, file.path(out, "pilot_tests.rds"))
write_precise(compact[both & flip], file.path(out, "pilot_marked_AB.tsv.gz"))
cells <- compact[, .(n = .N, n_wgbs = sum(is.finite(wgc_delta_pool)), n_cpg = sum(wgc_n_pool),
                wgbs = mean(wgc_delta_pool, na.rm = TRUE), common = mean(wgc_delta_common, na.rm = TRUE),
                evoc = mean(evc_delta_pool, na.rm = TRUE),
                emseq_ca = mean(emseq_CA, na.rm = TRUE), emseq_cac = mean(emseq_CAC, na.rm = TRUE),
                emseq_cc = mean(emseq_CC, na.rm = TRUE), wgbs_ca = mean(wgbs_CA, na.rm = TRUE),
                wgbs_cac = mean(wgbs_CAC, na.rm = TRUE), wgbs_cc = mean(wgbs_CC, na.rm = TRUE)),
                by = .(uq,pq)][order(uq,pq)]
write_precise(cells, file.path(out,"pilot_grid.tsv"))
print(cells[uq %in% c(1L,5L) & pq %in% c(1L,5L)])
cat("Saved site support, contrasts and group means in", out, "\n")
