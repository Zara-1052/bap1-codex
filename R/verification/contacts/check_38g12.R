# Rscript verification/contacts/check_38g12.R
# Exact signs, zero weights, keys, counts, fractions and selection. Allow
# 1e-16 absolute for normalized coefficients (two floating divisions at
# most O(1/584)). Gene index data are printed to 11 significant digits.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
source("verification/contacts/rebuilt_references.R")
restored <- reference_directory(38)
folder <- gene_table_dir
prior <- "../investigations/gene_contacts/results"
w <- readRDS(file.path(folder, "scale_weights.rds"))
w0 <- as.data.table(read_parquet(file.path(prior, "scale_weights.parquet")))
checks <- list()
for (k in c("within", "between")) {
    w[, (paste0(k, "_tail")) := sign(get(k))]
    w0[, (paste0(k, "_tail")) := sign(get(k))]
}
checks$weights <- check_columns(w, w0, "all tail weights in order",
    tolerance = 1e-16, exact = c("gene", "start", "within_tail", "between_tail"))
ties <- fread(file.path(folder, "ranking_ties.tsv.gz"))
t <- w0[ties, on = .(chrom, start, gene, reference)]
checks$ties <- check_columns(data.table(direction = as.integer(t$high) - as.integer(t$low)),
    data.table(direction = t$within_tail), "identity across tied cutoffs")
idx <- fread("../synthesis/data/gene_index.tsv.gz")
z <- as.data.table(read_parquet(file.path(prior, "grid.parquet")))
for (label in c("Kirrel3", "Ank3")) {
    symbol <- label
    example <- file.path("38_gene_contacts/examples", symbol)
    target <- idx[symbol == label]
    stopifnot(nrow(target) == 1L)
    sub <- z[gene == target$gene]
    sample <- fread(file.path(example, "pool_bins.tsv.gz"))
    bins <- sample[offset == 0L]
    expected <- w0[gene == target$gene & reference == "ac20"]
    bins[, within_tail := fcase(tail == "Higher", 1L, tail == "Lower", -1L, default = 0L)]
    checks[[paste(symbol, "bins")]] <- check_columns(bins, expected, paste(symbol, "weights"),
        keys = c("chrom", "start", "gene"), fields = "within_tail")
    stopifnot(nrow(bins) == target$bins, sum(bins$within_tail == 1) == target$n_per_tail)
    for (j in 0:15) {
        selected <- sample[offset == j]
        keys <- c("chrom", "start", "gene", "n")
        names0 <- paste0(c("M", "H", "T"), j)
        setnames(selected, c("M", "H", "T"), names0)
        checks[[paste(symbol, j)]] <- check_columns(selected, sub, paste(symbol, "pool", j), keys, names0)
    }
    response <- fread(file.path(example, "adult_high_minus_low.tsv"))
    names0 <- c("H", "F", "T", "M")
    setnames(response, names0, paste0("adult_", names0, "_gap"))
    checks[[paste(symbol, "change")]] <- check_columns(response, target, paste(symbol, "adult differences"),
        fields = paste0("adult_", names0, "_gap"), tolerance = 1e-10, relative = 5.01e-11)
    site <- fread(file.path(example, "site_counts.tsv.gz"))
    prior_site <- as.data.table(read_parquet(file.path(restored, paste0(target$chrom, ".parquet"))))[gene == target$gene]
    for (mark in c("M", "H", "T")) {
        actual <- site[[paste0(tolower(mark), "_pct")]]
        matrix0 <- as.matrix(prior_site[, paste0(mark, 0:15), with = FALSE])
        expected <- matrix0[cbind(match(site$pos, prior_site$pos), site$offset + 1L)]
        checks[[paste(symbol, mark)]] <- check_columns(data.table(pct = actual), data.table(pct = expected),
            paste(symbol, "site percentages", mark))
    }
}
write_comparisons(checks, "rebuilt/38g12_rankings.tsv")
