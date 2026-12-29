# Rscript verification/contacts/check_33b.R
# Panel H's staged row order has changed. Use the complete retained
# switch membership and all of the historical and live labels.
source("verification/contacts/compare.R")
out <- "33_compartments/tables"
old <- "../investigations/contacts/results"
checks <- list()
for (name in c("original_loci_check.tsv.gz", "original_trajectories.tsv")) {
    a <- fread(file.path(out, name))
    b <- fread(file.path(old, name))
    fields <- if (endsWith(name, ".gz")) c("chrom", "b100") else c("group", "trajectory")
    exact <- c("i", "start", "n_flip", "candidate_bins", grep("^n_", names(b), value = TRUE))
    checks[[name]] <- check_columns(a, b, name, keys = fields, tolerance = 1e-12, relative = 5e-10, exact = exact)
}
log <- readLines("../investigations/contacts/logs/development-initial.log")
rows <- grep("^rho dpc vs ", log, value = TRUE)
values <- as.numeric(sub("^np.float64\\((.+)\\)$", "\\1", unlist(regmatches(rows,
                     gregexpr("np.float64\\([-+.0-9e]+\\)", rows)))))
stopifnot(length(values) == 7L)
x <- fread(file.path(out, "switch_correlations.tsv"))
checks$rho <- check_columns(x, data.table(rho = values[c(1,3,5,6,7)]), "parent correlations", tolerance = 1e-12)
checks$p <- check_columns(x[1:2], data.table(p = values[c(2,4)]), "rank correlation tests", relative = 1e-9)
write_comparisons(checks, "33b.tsv")
