# Rscript verification/contacts/check_33j2.R
# Gene keys and decisions exact. Preserve ten significant digits for tables
# and 1e-12 absolute for grouped means and rank correlations.
source("verification/contacts/compare.R")
out <- "33_compartments/tables"
prior <- "../investigations/contacts/results"
keys <- list(switch_genes_annotation.tsv = c("chrom","b100"), switch_genes_all.tsv.gz = "gene",
             switch_genes_summary.tsv = c("cohort","development"), switch_genes_splits.tsv = c("controls_age","cohort"))
checks <- lapply(names(keys), function(file) {
    x <- fread(file.path(out, file))
    y <- fread(file.path(prior, file))
    exact <- unique(c(names(y)[vapply(y, is.integer, TRUE)],"tss","tss_bin","distance","b100",
                      "start","end","center","evoC_end","n_flip"))
    check_columns(x, y, file, keys[[file]], tolerance = 1e-12, relative = 5e-10, exact = exact)
})
selection <- readRDS(file.path(out,"switch_tss_assignments.rds"))
print(rbindlist(lapply(names(selection$groups), function(name) {
    x <- selection$groups[[name]]
    y <- selection$exact_groups[[name]]
    data.table(cohort = name, n = sum(x), changed = sum(x != y), gained = sum(!x & y), lost = sum(x & !y))
})))
write_comparisons(checks, "33j2.tsv")
