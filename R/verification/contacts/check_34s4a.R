# Rscript verification/contacts/check_34s4a.R
# Same tolerances as 34o1. Positive mass and all group assignments are
# discrete. Check every averaged weight against the stored NPZ matrices.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
weights <- readRDS(file.path(axis_tables,"balance_RNA_weights.rds"))
design <- readRDS(file.path(axis_tables,"balance_RNA_design.rds"))
old <- read_npz(file.path(axis_retained,"rna_weights.npz"))
stopifnot(setequal(names(old),names(weights)))
checks <- list(
    balance = check_axis_table("balance_RNA_checks.tsv.gz", c("subject","band","held_pc","held_u","mode","feature"),
                               tolerance = 1e-8),
    folds = check_axis_table("balance_RNA_folds.tsv", c("test","mode","held_PC","held_U","outcome"),
                              tolerance = 1e-8,signs = "contrast"),
    support = check_axis_table("balance_RNA_support.tsv",c("test","mode"),tolerance = 1e-8))
for (key in names(old)) {
    a <- cbind(design$keys, high = weights[[key]][,"high"], low = weights[[key]][,"low"])
    b <- cbind(design$keys, high = old[[key]][1,], low = old[[key]][2,])
    for (d in list(a,b)) d[, c("use_high","use_low") := .(high > 0,low > 0)]
    checks[[key]] <- check_columns(a,b,key,c("chrom","start","end"),tolerance = 1e-10)
}
write_comparisons(checks,"34s4a.tsv")
