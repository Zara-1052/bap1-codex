# Rscript verification/contacts/check_38g3.R
# Exact labels, row identities and nonzero counts. The archive prints
# 13 significant digits. For products of thousands of signed weights
# allow 1e-10 absolute + 1e-12 relative for sums and the t quantile.
# Test all signs and whether each interval excludes zero independently.
source("verification/contacts/compare.R")
folder <- "38_gene_contacts/tables"
prior <- "../investigations/gene_contacts/results"
checks <- list()
for (table in c("scale_change.tsv", "scale_libraries.tsv.gz", "scale_bounds.tsv")) {
    keys <- c("scope", "reference", "scale", "statistic", "mark",
              if (table == "scale_libraries.tsv.gz") "sample_id" else "stage")
    d <- fread(file.path(folder, table))
    o <- fread(file.path(prior, table))
    stopifnot(identical(names(d), names(o)))
    if (table == "scale_change.tsv") {
        for (x in list(d, o)) {
            x[, sign_estimate := sign(estimate)]
            x[, interval_excludes_zero := sample_lo > 0 | sample_hi < 0]
        }
    }
    if (table == "scale_bounds.tsv") {
        for (x in list(d, o)) {
            x[, above := mutant > pooled_high]
            x[, below := mutant < pooled_low]
        }
    }
    checks[[table]] <- check_columns(d, o, table, keys, tolerance = 1e-10, relative = 1e-12,
                                    exact = c("bins", "genes", "sign_estimate"))
}
plot <- fread(file.path(folder, "scale_comparison_plot.tsv"))
ref <- fread(file.path(prior, "scale_change.tsv"))[
    scope == "all" & reference == "ac20" & statistic == "contrast" & mark %in% c("H", "F", "T")]
ref[, scale := c(within = "Within genes", between = "Between genes",
                 within_minus_between = "Within minus between")[scale]]
ref[, stage := c(P12 = "P12", adult = "Adult", interaction = "Adult minus P12")[stage]]
ref[, mark := c(H = "5hmCG", F = "5hmCG share", T = "Total modified CG")[mark]]
checks$plot <- check_columns(plot, ref, "scale plot", c("scale", "stage", "mark"),
                            tolerance = 1e-10, relative = 1e-12, exact = c("bins", "genes"))
write_comparisons(checks, "38g3_scale_changes.tsv")
