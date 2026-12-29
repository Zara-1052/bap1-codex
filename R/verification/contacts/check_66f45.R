# Rscript verification/contacts/check_66f45.R
# Exact library memberships, gene counts and rank-based selections.
# Allow 1e-10 absolute for grouped sums and linear algebra with 8 rows.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
keys <- list(sex_and_overlap = "sample_id", global_means = c("context","subset","model"),
             pilot_splits = c("subset","selector","context","method"))
tests <- lapply(names(keys), function(name) {
    file <- paste0(name,".tsv")
    x <- fread(file.path(out,file), integer64 = "double")
    y <- fread(file.path(old,file), integer64 = "double")
    check_columns(x,y,name,keys[[name]],tolerance = 1e-10,
             exact = c("mapped_X","mapped_Y","total_mapped","df","n_library","n_gene","n_select","n_high","n_low","n_common"))
})
selection <- readRDS(file.path(out,"pilot_split_genes.rds"))
stopifnot(length(selection) == 42L, all(vapply(selection, function(q) !length(intersect(q$low, q$high)), TRUE)))
write_comparisons(tests,"66f45.tsv")
