# Rscript verification/contacts/check_34g.R
# Test exact roundtrip values separately from the 10-digit archive.
# Reassigned bins and each grid-cell sign count are discrete.
source("verification/contacts/compare.R")
source("34_regional/axis_grid.R")
source("shared/formats.R")
out <- "34_regional/tables"
prior <- "../investigations/contacts/results"
pd <- reticulate::import("pandas", convert = FALSE)
roundtrip <- function(path) as.data.table(reticulate::py_to_r(pd$read_csv(path, sep = "\t", float_precision = "round_trip")))
name <- "axis25_exact.tsv.gz"
old <- roundtrip(file.path(prior, name))
new <- roundtrip(file.path(out, name))
grid <- axis_grid(regional_bins(out))
checks <- list(exact = check_columns(new, old, name), retained = check_columns(grid, new, "roundtrip labels"))
keys <- list(axis25_minimal.tsv.gz = c("chrom","start","end"), axis25_grid.tsv = c("U_quintile", "PC_quintile"),
             axis25_rank.tsv = c("cohort","spec","predictor"), threshold_sensitivity.tsv = "method",
             threshold_grid.tsv = c("method","uq","pq"))
for (name in names(keys)) {
    x <- fread(file.path(out, name))
    y <- fread(file.path(prior, name))
    integer <- c("n","bins","n_CG","ncg","chromosomes","A_control","AtoB_marked","uq","pq",
                 "distinct_U","distinct_PC","reassigned_U","reassigned_PC","largest_n",grep("^n_", names(y), value = TRUE))
    checks[[name]] <- check_columns(x, y, name, keys = keys[[name]], exact = integer, tolerance = 1e-12, relative = 5e-10)
}
write_comparisons(checks, "34g.tsv")
