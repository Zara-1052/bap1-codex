# 34_regional/axis_grid.R
# One 25 kb observation for each bin passing the common-site rule.
source("shared/quantile_bins.R")
source("34_regional/regional_assays.R")
regional_bins <- function(directory = "34_regional/tables") {
    x <- readRDS(file.path(directory, "axis25.rds"))
    x[ncg >= 10L]
}
# Define quintiles before conditioning on any subgroup. Preserve the exact
# signals and labels so a downstream analysis never has to rank a rounded file.
axis_grid <- function(x, mark = "adult_ub_response", contact = "adult_change", groups = 5L) {
    z <- x[, .(chrom,start,end,adult_ctrl,P13_ctrl,P13_change,adult_change,both,never,
               flip,held,ncg,nref,genes_bp,islands_bp,atac_bp)]
    z[, c("U","PC") := .(x[[mark]], x[[contact]])]
    z[, uq := quantile_bins(U, groups, drop_duplicates = FALSE)]
    z[, pq := quantile_bins(PC, groups, drop_duplicates = FALSE)]
    for (endpoint in c(dna_marks, "amount_term", "composition_term", regional_marks)) {
        suffix <- if (endpoint %in% c("amount_term", "composition_term")) "" else "_response"
        z[, (endpoint) := x[[paste0("adult_", endpoint, suffix)]]]
    }
    z
}
grid_summary <- function(d) {
    measures <- c("U","PC","adult_ctrl","P13_ctrl","mc","hmc","total","fraction","composition_term",
                  "amount_term","k36me2","atac","ac")
    values <- list(bins = nrow(d), Mb = nrow(d) * .025, n_CG = sum(d$ncg),
                   chromosomes = uniqueN(d$chrom), A_control = sum(d$adult_ctrl > 0),
                   AtoB_marked = sum(d$both & d$flip))
    for (name in measures) {
        field <- d[[name]]
        values[[name]] <- mean(field)
        values[[paste0("median_", name)]] <- median(field)
        values[[paste0("q25_", name)]] <- quantile(field, .25, names = FALSE)
        values[[paste0("q75_", name)]] <- quantile(field, .75, names = FALSE)
    }
    for (name in dna_marks) {
        value <- d[[name]]
        values[[paste0("n_inc_", name)]] <- sum(value > 0)
        values[[paste0("n_dec_", name)]] <- sum(value < 0)
        values[[paste0("n_inc1_", name)]] <- sum(value > 1)
        values[[paste0("n_dec1_", name)]] <- sum(value < -1)
    }
    values$n_both_up <- sum(d$mc > 0 & d$hmc > 0)
    values$n_both_down <- sum(d$mc < 0 & d$hmc < 0)
    values
}
