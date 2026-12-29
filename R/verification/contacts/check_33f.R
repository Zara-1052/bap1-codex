# Rscript verification/contacts/check_33f.R
# The separate held-out sign checks preserve ties at six-place rounding.
# Five parts in 10^10 cover the printed table, 1e-12 covers summation.
source("verification/contacts/compare.R")
out <- "33_compartments/tables"
original <- "../investigations/contacts/results"
fold <- c("young_ctrl","young_mut","adult_ctrl","adult_mut")
keys <- list(held_folds.tsv = c("subset", fold), held_continuous.tsv = fold,
             held_summary.tsv = "subset")
tests <- lapply(names(keys), function(file) {
    now <- fread(file.path(out, file))
    ref <- fread(file.path(original, file))
    check_columns(now, ref, file, keys[[file]], tolerance = 1e-12, relative = 5e-10,
                  exact = c("n","n_min","n_max"))
})
d <- readRDS(file.path(out, "held_assignments.rds"))
stopifnot(length(d$selected) == 81L, all(rowSums(d$weights) == 19L))
for (i in seq_along(d$selected)) {
    x <- d$selected[[i]]
    stopifnot(!length(intersect(x$higher,x$rest)), setequal(x$all, union(x$higher,x$rest)))
}
summary <- fread(file.path(out, "held_summary.tsv"))
print(summary[, .(subset, change = adult_gt_02_ticks - adult_delta_gt_02)])
write_comparisons(tests, "33f.tsv")
