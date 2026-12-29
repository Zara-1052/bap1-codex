# 34_regional/section_34l1_two_ages.R
# Does the apparent advantage of the early map reflect the starting compartment?
# Unit  one 25 kb genomic bin and one assignment of six Hi-C samples at each age
# Inputs  34d and 34f measurements
# Outputs  34_regional/tables/age_pc1_{grid,relabel,stratified}.tsv and age_pc1_groups.rds
# Working directory  research/R. Rscript 34_regional/section_34l1_two_ages.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/age_fields.R")
source("34_regional/block_means.R")
out <- "34_regional/tables"
d <- regional_bins(out)
raw <- regional_libraries(d, out)
cat("Correlation of early and adult PC1 changes in", nrow(d), "bins",
    cor(d$P13_change,d$adult_change,method = "spearman"), "\n")

# 34l1.1  Separate agreement across ages from opposite map shifts ---------
# Cross two genotype effects. Neither measurement is the developmental
# change within controls. Positive PC1 shifts move toward compartment A.
grid <- d[, .(chrom,start,end,
    early = quantile_bins(P13_change,5L,FALSE), adult = quantile_bins(adult_change,5L,FALSE),
    y = adult_fraction_response, total = adult_total_response,
    hmc = adult_hmc_response, mc = adult_mc_response,
    early_shift = P13_change, adult_shift = adult_change, early_ctrl = P13_ctrl, adult_ctrl)]
cells <- grid[, c(list(n = .N), lapply(.SD, mean)), by = .(early,adult),
              .SDcols = c("y","total","hmc","mc","early_shift","adult_shift","early_ctrl","adult_ctrl")]
setorder(cells, early, adult)
print(cells[early %in% c(1L,5L) & adult %in% c(1L,5L)])
write_precise(cells, file.path(out,"age_pc1_grid.tsv"))

# 34l1.2  Does the genotype label matter? --------------------------------
# All 20 choices of three controls preserve the complete Hi-C profiles.
# The opposite choice reverses the effect. Keep both signs in the table.
# Combine each trio in increasing library order before subtracting to
# match ties among PC1 means recorded to three decimal places.
controls <- combn(1:6,3L)
targets <- unname(age_targets[c("hmc","fraction","total")])
labels <- list()
for (age in contact_ages) {
    tracks <- paste(age, hic_libraries, sep = "_")
    x <- as.matrix(raw[, ..tracks])
    for (i in seq_len(ncol(controls))) {
        ctrl <- controls[,i]
        mut <- setdiff(1:6,ctrl)
        change <- replicate_means(x[,mut]) - replicate_means(x[,ctrl])
        if (i == 1L) stopifnot(identical(change, d[[paste0(age, "_change")]]))
        rho <- cor(change, as.matrix(d[, ..targets]), method = "spearman")
        labels[[paste(age,i)]] <- data.table(stage = age, y = targets,
            ctrl_ix = paste(ctrl - 1L, collapse = "_"), observed = i == 1L, rho = as.numeric(rho))
    }
}
assignments <- rbindlist(labels)
print(assignments[, .(observed = rho[observed], low = min(rho), high = max(rho)), by = .(stage,y)])
write_precise(assignments, file.path(out,"age_pc1_relabel.tsv"))

# 34l1.3  Remove the average response of regions starting in similar states
# Use pooled PC1 deciles at both ages, then add CpG-density fifths and
# finally chromosome. Exclude strata of fewer than ten bins. Rerank the
# residuals after subtraction. This changes both the target and support.
strata <- d[, .(chrom, start, end, early = quantile_bins(P13_meanpc,10L,FALSE),
             adult = quantile_bins(adult_meanpc,10L,FALSE), ref = quantile_bins(nref,5L,FALSE))]
groups <- list(age_by_age_PC1 = c("early","adult"), PC1_and_CpG = c("early","adult","ref"),
               PC1_CpG_and_chr = c("early","adult","ref","chrom"))
fields <- c(early_pc, pc_change, unname(age_targets[c("fraction","hmc","total")]), ub_change)
x <- as.matrix(d[, ..fields])
rank_tests <- list()
for (design in names(groups)) {
    terms <- groups[[design]]
    block <- regional_groups(x, strata[, ..terms])
    support <- block$n[block$index]
    strata[, (design) := support]
    centered <- x - block$mean[block$index, ]
    eligible <- centered[support >= 10L, ]
    associations <- cor(eligible, method = "spearman")
    predictors <- c(early_pc,pc_change,ub_change)
    rank_tests[[design]] <- data.table(stratification = design, n = nrow(eligible), x = predictors,
                                       as.data.table(associations[predictors, ]))
    cat(design, nrow(eligible), "used,", sum(support < 10L), "outside supported strata\n")
}
result <- rbindlist(rank_tests)
print(result[, .(stratification,x,adult_fraction_response,adult_hmc_response,adult_total_response)])
write_precise(result, file.path(out, "age_pc1_stratified.tsv"))
saveRDS(list(grid = grid, strata = strata, controls = controls, libraries = hic_libraries),
        file.path(out,"age_pc1_groups.rds"))
cat("Saved PC1 labels, joint groups and within-group comparisons in", out, "\n")
