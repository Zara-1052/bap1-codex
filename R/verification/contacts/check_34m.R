# Rscript verification/contacts/check_34m.R
# Verify the observed and single-pair ranks, permutation counts, signs
# and the 1e-8 near-tie rule. Only ten printed digits and rank summation
# have an allowance. Retain the entire R distribution separately.
source("verification/contacts/axis_comparison.R")
checks <- list(
    dna = check_axis_table("evoc_relabel.tsv", c("outcome","predictor"), tolerance = 1e-12, signs = "rho"),
    assays = check_axis_table("assay_relabel.tsv",c("assay","mode","outcome"),tolerance = 1e-12,signs = "rho"),
    pairs = check_axis_table("assay_pairs.tsv",c("assay","mode","outcome","control","mutant"),tolerance = 1e-12,signs = "rho"))
z <- fread(file.path(axis_tables,"assay_assignments.tsv"))
d <- melt(z, id.vars = c("assay","mode","controls"), variable.name = "outcome",value.name = "rho", variable.factor = FALSE)
votes <- d[, .(n_abs_ge = 2L * sum(abs(rho) >= abs(rho[1]) - 1e-8), permutations = 2L * .N),by = .(assay,mode,outcome)]
checks$votes <- check_columns(votes,fread(file.path(axis_prior,"assay_relabel.tsv")),
                             "independent vote", c("assay","mode","outcome"), fields = names(votes))
write_comparisons(checks,"34m.tsv")
