# Rscript verification/contacts/check_38i.R
# Require exact support and feasibility status in all rows. Numeric
# tolerance 1e-9 plus 1e-12 relative for analytic contrasts, matching the
# reconstruction identity for the signed sums of at most 62,567 increments.
# For external HiGHS solutions and the independently optimized dual use
# the original absolute tolerances of 3e-6 and 1e-7, respectively.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
folder <- gene_table_dir
original <- "../investigations/gene_contacts/results"
checks <- list()
for (tag in c("scale_joint", "scale_ipm", "scale_dual")) {
    file <- if (tag == "scale_dual") paste0(tag, ".tsv") else paste0(tag, ".tsv.gz")
    a <- fread(file.path(folder, file))
    b <- fread(file.path(original, file))
    stopifnot(identical(names(a), names(b)))
    keys <- if (tag == "scale_dual") c("reference", "local", "mark") else
        c("reference", "population", "local", "omitted", "stage", "mark", "assignment")
    checks[[tag]] <- check_columns(a, b, tag, keys, tolerance = 1e-9, relative = 1e-12,
        exact = c("bins", "genes", "lp", "between_feasible", "joint_feasible"))
    if (tag != "scale_dual") {
        file <- paste0(tag, "_range.tsv")
        x <- fread(file.path(folder, file))
        y <- fread(file.path(original, file))
        for (z in list(x, y)) z[, excludes_zero := lo > 0 | hi < 0]
        checks[[file]] <- check_columns(x, y, file, c("reference", "local", "stage", "mark", "quantity"),
                                         tolerance = 1e-9, relative = 1e-12)
    }
}
lp <- fread(file.path(folder, "lp_endpoints.tsv"))
synthetic <- fread(file.path(folder, "dual_synthetic.tsv"))
stopifnot(nrow(synthetic) == 144, max(abs(synthetic$error)) <= 1e-7,
          nrow(lp) == 64, all(abs(lp$error) <= 3e-6))
# The IPM log is in ranking, local, mark, maximum, minimum order.
lines <- readLines("../investigations/gene_contacts/logs/joint_ipm_nopresolve.log")
fields <- strsplit(grep("^highs-ipm ", lines, value = TRUE), " ")
ipm <- lp[method == "highs-ipm"]
comparison <- data.table(endpoint = vapply(fields, function(x) if (x[2] == "-1") "joint_high" else "joint_low", ""),
    measured = as.numeric(vapply(fields, "[", "", 4L)), iterations = as.integer(vapply(fields, "[", "", 6L)))
checks$endpoints <- check_columns(ipm, comparison, "interior-point endpoint", fields = c("endpoint", "measured"),
                                    tolerance = 3e-6)
print(table(iterations_match = comparison$iterations == ipm$iterations))
write_precise(cbind(ipm, old_iterations = comparison$iterations, old_measured = comparison$measured),
    "verification/contacts/38i_endpoint_iterations.tsv")
# Reconstruct each reranked gene and bin selection from archived observations
# without calling the weight code. Use first occurrence for equal local scores.
x <- as.data.table(read_parquet(file.path(original, "scale_input.parquet")))
d <- as.data.table(read_parquet(file.path(original, "grid.parquet"), c("chrom", "start", "gene", "n")))
s <- as.data.table(read_parquet(file.path(original, "secondary.parquet")))
x[, n := d[x, on = .(chrom, start, gene), n]]
x[, P21ratio := log2(s$P21_IP + .01) - log2(s$P21_input + .01)]
x[, index := .I]
membership <- readRDS(file.path(folder, "joint_memberships.rds"))
for (id in names(membership)) {
    actual <- membership[[id]]
    info <- actual$labels
    cells <- x[cc != info$omitted]
    if (info$population == "dense") cells <- cells[n >= 25L]
    cells <- cells[gene %in% cells[, .N, by = gene][N >= 6L, gene]]
    cells[, score := get(info$reference)]
    genes <- cells[, .(level = mean(score)), by = gene][order(level, gene)]
    count <- nrow(genes) %/% 5L
    high <- tail(genes$gene, count)
    low <- head(genes$gene, count)
    cells[, between := as.integer(gene %in% high) - as.integer(gene %in% low)]
    cells[, within := as.integer(frank(-score, ties.method = "first") <= .N %/% 5L) -
                      as.integer(frank(score, ties.method = "first") <= .N %/% 5L), by = gene]
    if (info$local == "top") cells[between < 1L, within := 0]
    checks[[id]] <- check_columns(data.table(index = actual$index, between = actual$between,
        within = actual$within), cells[, .(index, between, within)], paste("omission", id))
}
write_comparisons(checks, "38i_joint.tsv")
