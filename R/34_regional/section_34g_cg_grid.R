# 34_regional/section_34g_cg_grid.R
# Do changes in H2AK119ub and PC1 predict different aspects of modified CG?
# Unit  a clean 25 kb bin with at least ten common CpGs
# Inputs  34f axis25.rds. Outputs  34_regional/tables/axis25_{grid.tsv,
#          rank.tsv,exact.tsv.gz,minimal.tsv.gz} and threshold_{sensitivity,grid}.tsv
# Working directory  research/R. Rscript 34_regional/section_34g_cg_grid.R

suppressPackageStartupMessages(library(data.table))
source("shared/decimal_input.R")
source("shared/precision.R")
source("34_regional/axis_grid.R")
setDTthreads(1L)
out <- "34_regional/tables"
d <- regional_bins(out)
cat(nrow(d), "eligible bins,", sum(d$ncg), "common CpGs\n")

# 34g.1  Cross adult shifts, retaining binned and continuous measurements --
# U is the difference between genotype means of within-library percentile
# ranks. PC is the difference in mean HOMER PC1. Both are mutant minus control.
grid <- axis_grid(d)
compact <- grid[, .(chrom, start, end, ncg, U, PC, uq, pq, k36me2, mc, hmc, total, fraction)]
print(compact[1:3])
write_precise(compact, file.path(out, "axis25_exact.tsv.gz"))
write_precise(compact, file.path(out, "axis25_minimal.tsv.gz"), digits = 10L)
cells <- grid[, grid_summary(.SD), by = .(U_quintile = uq, PC_quintile = pq)][order(U_quintile, PC_quintile)]
print(cells[, .(U_quintile, PC_quintile, bins, U, PC, mc, hmc, total, fraction)])
write_precise(cells, file.path(out, "axis25_grid.tsv"))

# 34g.2  Are broad associations also present in unmarked and closed regions?
# Some assays are absent outside their called peaks. That comparison has
# its own restricted population. No continuous effect is thresholded here.
sets <- list(all = rep(TRUE, nrow(d)), higher_CG = d$ncg >= 100, "200_CG" = d$ncg >= 200,
    A = d$adult_ctrl > 0, B = d$adult_ctrl < 0, no_gene = d$genes_bp == 0, no_island = d$islands_bp == 0,
    no_ATAC = d$atac_bp == 0, no_called_U = d$ub_bp == 0, has_U_fold = !is.na(d$adult_H2AK119ub_fold),
    marked = d$both, marked_AtoB = d$both & d$flip, never_marked = d$never, unmarked_AtoB = d$never & d$flip,
    P13_A_adult_A = d$P13_ctrl > 0 & d$adult_ctrl > 0, P13_B_adult_B = d$P13_ctrl < 0 & d$adult_ctrl < 0,
    avoid_chr6_chr8 = !d$chrom %in% c("chr6", "chr8"))
ranks <- list()
for (population in names(sets)) {
    group <- sets[[population]]
    definitions <- list(base = c("adult_ub_response", "adult_change", "adult_k36me2_response"))
    if (population == "all") {
        definitions$log <- c("adult_ub_logdiff", "adult_change", "adult_k36me2_logdiff")
        definitions$rankPC <- c("adult_ub_response", "adult_rankdiff", "adult_k36me2_response")
    }
    if (population == "has_U_fold") definitions$DiffBind <- c("adult_H2AK119ub_fold", "adult_change", "adult_k36me2_response")
    for (method in names(definitions)) {
        fields <- c(definitions[[method]], paste0("adult_", dna_marks, "_response"))
        x <- as.matrix(d[group, ..fields])
        colnames(x) <- c("U", "P", "K", dna_marks)
        correlation <- cor(x, method = "spearman", use = "pairwise.complete.obs")
        ranks[[paste(population, method)]] <- data.table(cohort = population, spec = method,
                   predictor = c("U", "P", "K"), n = nrow(x), as.data.table(correlation[1:3, ]))
    }
}
summary <- rbindlist(ranks)
print(summary[cohort == "all"])
write_precise(summary, file.path(out, "axis25_rank.tsv"))

# 34g.3  Can a change in decimal precision move a bin across a cut? ---------
# The archived 10-digit export carries the original group IDs. Re-ranking
# those printed values is a separate test. Also round both predictors to
# eight decimal places to keep ties at the same assay precision.
export <- as.data.table(tsv_decimal(file.path(out, "axis25_minimal.tsv.gz")))
stopifnot(all(export$uq == grid$uq), all(export$pq == grid$pq), all(export$start == grid$start))
# Correlations use each version of both predictor and response. The
# cell means below hold the full-precision DNA values fixed in all versions.
versions <- list(source = compact[, .(U, PC, total, fraction)], export = export[, .(U, PC, total, fraction)],
                 tied = compact[, .(U = round(U, 8L), PC = round(PC, 8L), total, fraction)])
qc <- cell_means <- assigned <- list()
for (method in names(versions)) {
    v <- versions[[method]]
    u <- quantile_bins(v$U, 5L, FALSE)
    p <- quantile_bins(v$PC, 5L, FALSE)
    tab <- compact[, .(mc = mean(mc), hmc = mean(hmc), total = mean(total), fraction = mean(fraction), n = .N),
                   by = .(uq = u, pq = p)][order(uq, pq)]
    if (method == "source") baseline <- tab
    largest <- vapply(c(dna_marks, "n"), function(k) max(abs(tab[[k]] - baseline[[k]])), 0)
    qc[[method]] <- data.table(method, n = nrow(v), distinct_U = length(unique(v$U)), distinct_PC = length(unique(v$PC)),
        reassigned_U = sum(compact$uq != u), reassigned_PC = sum(compact$pq != p),
        rho_PC_share = cor(v$PC, v$fraction, method = "spearman"),
        rho_U_sum = cor(v$U, v$total, method = "spearman"),
        largest_mc = largest["mc"], largest_hmc = largest["hmc"], largest_sum = largest["total"],
        largest_share = largest["fraction"], largest_n = largest["n"])
    cell_means[[method]] <- cbind(tab, method = method)
    assigned[[method]] <- data.table(chrom = compact$chrom, start = compact$start, end = compact$end, method, uq = u, pq = p)
}
print(rbindlist(qc))
write_precise(rbindlist(qc), file.path(out, "threshold_sensitivity.tsv"))
write_precise(rbindlist(cell_means), file.path(out, "threshold_grid.tsv"))
saveRDS(rbindlist(assigned), file.path(out, "threshold_assignments.rds"))
cat("Saved grid, ranks, round-trip values and threshold sensitivity in", out, "\n")
