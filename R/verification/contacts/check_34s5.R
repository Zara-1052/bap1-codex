# Rscript verification/contacts/check_34s5.R
# Verify all parental keys, masked support, models, changes, permutation
# statistics and assignments. Apply established regression thresholds.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
saved <- readRDS(file.path(axis_tables,"trans_RNA_support.rds"))
old <- as.data.table(read_parquet(file.path(axis_retained,"atac_mask.parquet"),
                      c("chrom","start","full_n","full_fraction")))
counts <- old[, .(n = .N,n_mask = sum(full_n >= 10L & is.finite(full_fraction))),
              by = .(chrom,b100 = start %/% 100000L)][n >= 3]
keys <- fread(file.path(axis_prior,"trans_axis_bins.tsv.gz"),select = c("chrom","b100"))
expected <- counts[keys,on = .(chrom,b100)]
labels <- c("metric","model","stage","outcome")
checks <- list(inputs = check_columns(saved$local,expected,"child support",c("chrom","b100")),
    metrics = check_axis_table("trans_RNA_models.tsv",c("cohort","metric","outcome","model")),
    changes = check_axis_table("trans_RNA_improvement.tsv",c("cohort","metric","outcome","model1","model2")),
    labels = check_axis_table("trans_RNA_perms.tsv",c(labels,"control_indices"),signs = "rho"),
    residuals = check_axis_table("trans_RNA_residual.tsv",labels,c("n_ge","n_perms"),signs = "resid_rho"))
write_comparisons(checks,"34s5.tsv")
