# Rscript verification/contacts/check_32m.R
# Reconcile the numbers of mirror positions, allele directions and every
# observation in the main release. Keep the original 10-digit bound.
source("verification/contacts/compare.R")
out <- "32_promoters/tables"
prior <- "../investigations/contacts/results"
keys <- list(orientation_summary.tsv = c("scheme","width","definition","cohort"),
             orientation_by_sample.tsv = c("scheme","width","definition","quintile","sample"),
             orientation_genes.tsv.gz = c("name","definition"))
checks <- list()
for (file in names(keys)) {
    a <- fread(file.path(out, file))
    b <- fread(file.path(prior, file))
    checks[[file]] <- check_columns(a, b, file, keys = keys[[file]],
          exact = c("genes","offsets","median_offsets","prefer_body","n_ge_of_20","n","length","valid_distances"),
          tolerance = 1e-11, relative = 5e-10)
}
write_comparisons(checks, "32m.tsv")
