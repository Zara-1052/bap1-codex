# Rscript verification/contacts/check_66h3.R
# Exact sample, tile totals and permutation denominators. Verify the
# two-sided extreme counts after reconstruction from archived fractions.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
prior <- "../investigations/noncg/results"
group <- c("selector","context","population","stage")
tests <- list()
for (type in c("effects","ratios")) {
    path <- paste0("GST_library_",type,".tsv")
    x <- fread(file.path(out,path), colClasses = c(batch = "character"))
    y <- fread(file.path(prior,path), colClasses = c(batch = "character"))
    key <- c(group,if (type == "effects") "batch" else "track")
    if (type == "effects") for (label in c("batch","pair")) {
        count <- paste0("n_",label,"_perm")
        field <- if (label == "batch") "two_sided_batch_permutation" else "two_sided_pair_swap"
        x[, (paste0(label, "_extreme")) := round(get(field) * get(count))]
        y[, (paste0(label, "_extreme")) := round(get(field) * get(count))]
    }
    exact <- c(names(y)[vapply(y,is.integer,TRUE)], "batch_extreme","pair_extreme")
    tests[[type]] <- check_columns(x,y,type,key,tolerance = 1e-11,
                             relative = if (type == "effects") 5e-9 else 5e-10, exact = exact)
}
write_comparisons(tests,"66h3.tsv")
