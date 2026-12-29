# Rscript verification/contacts/check_38p12.R
# Exact terms, row counts, grouping, orientation and chromosome assignment.
# The models regularize after converting between correlation and covariance
# forms. Allow 1e-8 on held-out scores and relative 1e-8 on unnormalized
# sums of squares, with the original 1e-6 prediction check done in 38p2.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- gene_table_dir
prior <- "../investigations/gene_contacts/results"
checks <- list()
files <- list(anatomy.tsv = c("sample", "weight", "mark", "stat"),
    scale_terms.tsv = "set", scale_q2.tsv = c("scope", "level", "weight", "outcome", "test"),
    scale_blocks.tsv.gz = c("scope", "level", "weight", "outcome", "predictor", "chr"))
for (file in names(files)) {
    x <- fread(file.path(out, file))
    y <- fread(file.path(prior, file))
    stopifnot(setequal(names(x), names(y)))
    if (file %in% c("scale_q2.tsv", "anatomy.tsv")) {
        for (d in list(x, y)) d[, outside := lo > 0 | hi < 0]
    }
    checks[[file]] <- check_columns(x, y, file, files[[file]],
        tolerance = if (file == "anatomy.tsv") 1e-10 else 1e-8,
        relative = if (file == "scale_blocks.tsv.gz") 1e-8 else 1e-12, exact = c("bins", "genes", "units"))
}
# Recover eligible IDs from the original source. Verify every prediction's
# held-out chromosome and training targets and recompute each loss sum.
bins <- as.data.table(read_parquet(file.path(prior, "scale_input.parquet")))
bins[, row := .I]
blocks <- fread(file.path(out, "scale_blocks.tsv.gz"))
for (scope_name in c("all", "high", "long", "strict")) {
    x <- switch(scope_name, all = bins, high = bins[RNA_c >= 50], long = bins[bin_count >= 20],
                strict = bins[rna_exact & names_match])
    x <- x[gene %in% x[, .N, by = gene][N >= 6L, gene]]
    for (level_name in c("within", "between")) for (method in c("bin", "gene")) {
        key <- paste(scope_name, level_name, method, sep = "_")
        saved <- readRDS(file.path(out, "batch_transfer", paste0(key, ".rds")))
        n <- x[, .N, by = gene]
        gene <- if (level_name == "within") x$gene else n$gene
        rows <- if (level_name == "within") x$row else gene
        coverage <- n$N[match(gene, n$gene)]
        mass <- if (level_name == "within") 1 / coverage else rep(1, length(gene))
        if (method == "bin") mass <- mass * coverage
        stopifnot(all(saved$unit == rows), all(saved$chromosome == x$cc[match(gene, x$gene)]),
                  max(abs(saved$mass - mass)) < 1e-14,
                  identical(saved$trained_on, c("T2", "T1", "F2", "F1", "H2", "H1", "M2", "M1")))
        observed <- saved$actual
        score <- blocks[scope == scope_name & level == level_name & weight == method & predictor != "raw"]
        rows <- rbindlist(lapply(names(saved$predictions), function(id) {
            y <- saved$predictions[[id]]
            sse <- rowsum((observed - y)^2 * mass, saved$chromosome)
            data.table(predictor = id, outcome = rep(colnames(observed), each = 19), chr = rep(1:19, ncol(y)),
                       sse = as.vector(sse))
        }))
        checks[[key]] <- check_columns(rows, score, key, c("predictor", "outcome", "chr"),
                                        "sse", tolerance = 1e-8, relative = 1e-12)
    }
}
write_comparisons(checks, "38p12_variance_transfer.tsv")
