# Rscript verification/contacts/check_33e.R
# Exact genomic pairs, sample assignment, selection counts and permutation
# tails. Numerical bound is 1e-11 absolute for up to tens of thousands of
# PC1 summands plus 5e-10 relative for the source's ten printed digits.
source("verification/contacts/compare.R")
out <- "33_compartments/tables"
original <- "../investigations/contacts/results"
fold <- c("held_P13", "held_adult")
keys <- list(crossfit_pairs.tsv.gz = c(fold,"chrom","case_start"),
        crossfit_matching.tsv = fold, blind_trajectory.tsv = "class",
        crossfit_folds.tsv = c("class", "measure", fold),
        crossfit_chromosomes.tsv = c("class", fold, "chrom"),
        crossfit_trajectory.tsv = c("class", "measure", "effect"),
        crossfit_permutations.tsv.gz = c("class","measure","early_control_indices","adult_control_indices"))
tests <- lapply(names(keys), function(file) {
    now <- fread(file.path(out, file))
    ref <- fread(file.path(original, file))
    exact <- c("n","min_n","max_n","comparison_start","n_target","matched","unique_comparisons",
               "permutations","n_ge","n_le","n_abs_ge")
    if (file == "crossfit_trajectory.tsv") {
        rows <- merge(now, ref, by = keys[[file]])
        for (field in c("estimate", "chrom_boot_025", "chrom_boot_975")) {
            stopifnot(identical(sign(rows[[paste0(field,".x")]]), sign(rows[[paste0(field,".y")]])))
        }
    }
    check_columns(now, ref, file, keys[[file]], tolerance = 1e-11, relative = 5e-10, exact = exact)
})
draws <- readRDS(file.path(out, "crossfit_draws.rds"))
stopifnot(nrow(draws) == 3000L, all(rowSums(draws) == 19L))
write_comparisons(tests, "33e.tsv")
