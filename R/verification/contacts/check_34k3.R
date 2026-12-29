# Rscript verification/contacts/check_34k3.R
# Compare every rank correlation to the ten-digit source tables. Also
# reconstruct pair membership and block support from the earlier table
# by independent matching of text keys, checking all omitted positions.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
checks <- list(
    scale = check_axis_table("axis_scale.tsv", c("reference","block_bp","predictor"), tolerance = 1e-12),
    lags = check_axis_table("axis_lags.tsv", c("bp","anchor"), tolerance = 1e-12),
    trans = check_axis_table("axis_trans.tsv", c("age","method"), tolerance = 1e-12))
old <- as.data.table(read_parquet(file.path(axis_retained, "axis25.parquet"), c("chrom","start","end","ncg")))[ncg >= 10]
res <- readRDS(file.path(axis_tables,"axis_blocks.rds"))
checks$keys <- check_columns(res$keys, old, "pair order", fields = names(res$keys))
for (width in names(res$blocks)) {
    k <- as.integer(width) %/% 25000L
    block <- old[, .(n = .N), by = .(chrom, block = start %/% as.integer(width))]
    block[, eligible := 4L * n >= 3L * k]
    checks[[paste(width, "blocks")]] <- check_columns(res$blocks[[width]], block, paste(width,"blocks"), c("chrom","block"))
}
id <- paste(old$chrom, old$start)
for (width in names(res$edges)) {
    pair <- match(paste(old$chrom, old$start + as.integer(width)), id)
    edges <- data.table(left = which(!is.na(pair)), right = pair[!is.na(pair)])
    checks[[paste(width,"edges")]] <- check_columns(res$edges[[width]], edges, paste(width, "edges"))
}
write_comparisons(checks, "34k3.tsv")
