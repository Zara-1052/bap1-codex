# Rscript verification/contacts/check_34r4.R
# Same chromosome solve and interval conventions as 34k1. Check the
# specific coverage and genomic subsets against the retained RNA map.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
r <- as.data.table(read_parquet(file.path(axis_retained,"rna25.parquet")))
if (is.list(r$single)) r[, single := vapply(single,function(x) if (length(x)) as.character(x) else NA_character_,"")]
a <- as.data.table(read_parquet(file.path(axis_retained,"axis25.parquet")))[ncg >= 10L]
members <- r[, .(chrom,start,end,all = TRUE,zero = cov_count == 0,sparse = cov_count %between% c(1,99),
    moderate = cov_count %between% c(100,499),active = cov_count >= 500,clean_gene = !is.na(single),
    remote = clear_all_100,marked_AB = a$both & a$flip)]
new <- readRDS(file.path(axis_tables,"rna_ablation_design.rds"))
checks <- list(keys = check_columns(new$cohorts,members,"ablation populations"),
    models = check_axis_table("rna_ablation_models.tsv",c("cohort","outcome","model")),
    gains = check_axis_table("rna_ablation_gains.tsv",c("cohort","outcome","model1","model2")),
    rankings = check_axis_table("rna_context_rank.tsv",c("cohort","predictor","response"),tolerance = 1e-12, signs = "rho"))
write_comparisons(checks,"34r4.tsv")
