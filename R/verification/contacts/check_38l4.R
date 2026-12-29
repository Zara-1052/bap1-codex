# Rscript verification/contacts/check_38l4.R
# Exact genomic keys, sample IDs, coverage and eligibility. Tolerances
# 1e-10 absolute + 5e-12 relative for 12-digit summaries, and absolute 1e-8
# against the earlier 10-digit discordance summaries. Check all 448 splits.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
folder <- gene_table_dir
prior <- "../reviews/synthesis_gene_check/results"
noncg <- "../investigations/noncg/results"
discordance <- "../investigations/discordance/results"
checks <- list()
counts <- fread(file.path(folder, "ca_counts.tsv.gz"))
reference <- fread(file.path(noncg, "deep_counts.tsv.gz"))
for (context_id in c("CA", "CH")) {
    fields <- c("meth_reads", "total_coverage", "n_ch_sites")
    original <- copy(reference)
    setnames(original, paste0(context_id, "_", fields), fields)
    checks[[context_id]] <- check_columns(counts[context == context_id], original,
        paste(context_id, "original counts"), c("gene_id", "sample_id"), fields = fields)
}
inputs <- readRDS(file.path(folder, "ca_inputs.rds"))
gene_info <- fread(file.path(noncg, "deep_gene.tsv.gz"))[match(inputs$genes$gene_id, gene_id)]
new <- data.table(gene_id = inputs$genes$gene_id, CA_d_raw = inputs$predictions$CA_d_raw,
    CA_d_ols_lambda = inputs$predictions$CA_d_ols_lambda)
checks$gene <- check_columns(new, gene_info, "adjusted CA", "gene_id", fields = names(new), tolerance = 1e-10)
d <- fread(file.path(folder, "decomposition.tsv"))
checks$decomposition <- check_columns(d, fread(file.path(prior, "decomposition.tsv")),
    "whole-span chemical terms", c("unit", "group", "metric"), tolerance = 1e-10, relative = 5.01e-12,
    exact = c("before", "n"))
original <- fread(file.path(discordance, "composition.tsv"))
keys <- c("unit", "group", "metric")
view <- d[!startsWith(metric, "H_")]
checks$whole <- check_columns(view, original[view, on = keys, nomatch = NULL],
    "early whole-span estimates", keys, fields = c("mean", "n", "before", "F1", "F2", "M1", "M2"),
    tolerance = 1e-8, exact = c("n", "before"))
sq <- view[metric != "F", .(unit, group, metric = paste0("sq_", metric), mean = batch_product)]
checks$products <- check_columns(sq, original[sq, on = keys, nomatch = NULL],
    "cross-batch products", keys, "mean", tolerance = 1e-7)
splits <- fread(file.path(folder, "split_review.tsv"))
checks$splits <- check_columns(splits, fread(file.path(discordance, "composition_splits.tsv")),
    "opposite donor groups", c("unit", "group", "selection", "training", "minimum", "metric"),
    fields = names(splits), tolerance = 1e-9, exact = c("n", "tested"))
ca <- fread(file.path(folder, "ca.tsv"))
checks$ranks <- check_columns(ca, fread(file.path(prior, "ca.tsv")),
    "isolated long genes", c("source", "evaluation", "metric"), tolerance = 1e-10, relative = 5.01e-12, exact = "n")
gene_ranks <- fread(file.path(discordance, "gene_associations.tsv"))[genes == "isolated_long"]
setnames(gene_ranks, c("predictor", "CG_evaluation", "rho"), c("source", "evaluation", "estimate"))
selected <- ca[!startsWith(metric, "T_minus")]
keys <- c("source", "evaluation", "metric")
checks$existing <- check_columns(selected, gene_ranks[selected, on = keys, nomatch = NULL],
    "independent CA contrasts", keys, fields = c("n", "estimate"), tolerance = 1e-8, exact = "n")
write_comparisons(checks, "38l4_CA.tsv")
