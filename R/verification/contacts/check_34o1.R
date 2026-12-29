# Rscript verification/contacts/check_34o1.R
# Fits stop at an absolute deviance difference of 1e-10 and the original
# covariate balance criterion is 1e-6. Check every averaged weight to
# 1e-10, its sign exactly, and every fitted statistic to 1e-8 plus 5e-10
# relative for the ten-digit exported values. Do not relax these limits
# for poorly supported designs.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
weights <- readRDS(file.path(axis_tables,"balance_weights.rds"))
old <- read_npz(file.path(axis_retained,"weights.npz"))
stopifnot(setequal(names(old),names(weights)))
q <- as.data.table(read_parquet(file.path(axis_retained,"axis25.parquet"),c("chrom","start","end","ncg")))[ncg >= 10L]
fits <- readRDS(file.path(axis_tables,"balance_fits.rds"))
checks <- list(order = check_columns(fits$keys,q,"input order",fields = names(fits$keys)))
controls <- c("subject","band","held_pc","held_u","mode")
checks$checks <- check_axis_table("balance_checks.tsv.gz", c(controls,"feature"), tolerance = 1e-8)
checks$splits <- check_axis_table("balance_splits.tsv.gz", c(controls,"metric"), c("n_high","n_low"),tolerance = 1e-8)
for (key in names(old)) {
    a <- cbind(fits$keys, high = weights[[key]][,"high"], low = weights[[key]][,"low"])
    b <- cbind(fits$keys, high = old[[key]][1,], low = old[[key]][2,])
    for (d in list(a,b)) d[, c("use_high","use_low") := .(high > 0,low > 0)]
    checks[[key]] <- check_columns(a,b,key,c("chrom","start","end"),tolerance = 1e-10)
}
write_comparisons(checks,"34o1.tsv")
