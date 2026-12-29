# Rscript verification/contacts/check_38n.R
# Require exact bin, sample, map and site membership and every float32
# grid value. Per-peak averages and expected curves may differ at 1e-11
# absolute + 1e-12 relative due to summation and 13-digit export.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- gene_table_dir
ref <- "../investigations/gene_contacts/results"
checks <- list()
for (name in c("mirrors", "peaks", "triples", "peak_contacts", "shared_grid")) {
    table <- if (name == "peaks") "peak_DNA" else name
    new <- readRDS(file.path(out, paste0(table, ".rds")))
    prior <- read_parquet(file.path(ref, paste0(name, ".parquet")))
    stopifnot(setequal(names(new), names(prior)))
    exact <- c("focal", "other", "partner", "n_anchor", "n_pairs", "peak", "center", "inside15", "same")
    if (name %in% c("mirrors", "triples", "shared_grid")) exact <- names(prior)
    checks[[name]] <- check_columns(new, prior, paste(name, "in order"), tolerance = 1e-11,
                                    relative = 1e-12, exact = exact)
    rm(new, prior)
}
for (file in c("coverage.tsv", "reference.tsv.gz", "direct.tsv", "direct_mutant.tsv", "control_restriction.tsv")) {
    a <- fread(file.path(out, file))
    b <- fread(file.path(ref, file))
    exact <- setdiff(names(b), c("ice", "raw", "r", "ice_avg", "raw_avg"))
    checks[[file]] <- check_columns(a, b, file, tolerance = 1e-11, relative = 1e-12, exact = exact)
}
write_comparisons(checks, "38n_pixels.tsv")
