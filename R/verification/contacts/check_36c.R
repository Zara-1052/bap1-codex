# Exact region order and membership, including excluded and incomplete
# windows. The 11-digit TSV bound is 5e-11 relative, with a separate
# absolute 2e-10 allowance for double reductions and weighted products.
source("verification/contacts/compare.R")
out <- "36_architecture/tables"
r <- "../investigations/architecture/results"
checks <- list()
for (name in c("reference.tsv.gz","cohorts.tsv","lab_profiles.tsv.gz")) {
    actual <- fread(file.path(out, name))
    archived <- fread(file.path(r, name))
    checks[[name]] <- check_columns(actual, archived, name, tolerance = 2e-10, relative = 5.1e-11,
           exact = c("idx","start","end","center","n25","n100","cells","median_contacts"))
}
x <- fread(file.path(out, "sequence_density.tsv"))
stopifnot(all(x$same_printed == is.finite(x$cpg)),
          all(is.finite(x$cpg) == (x$complete & x$valid_pairs > 0)))
old_grid <- readRDS("verification/contacts/36a1_first/grid.rds")
new_grid <- readRDS(file.path(out, "grid.rds"))
checks$bins <- check_columns(new_grid, old_grid, "original coordinate assignments",
                             fields = setdiff(names(new_grid),"cpg"))
write_comparisons(checks, "36c.tsv")
