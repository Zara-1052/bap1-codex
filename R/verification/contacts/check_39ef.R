# Rscript verification/contacts/check_39ef.R
# Exact memberships, weights within 1e-12 absolute and 13-digit fields
# within 1e-10 absolute + 1e-12 relative. Recompute all nine main
# reranked values separately from coordinates and all eligible counts.
source("shared/formats.R")
source("verification/contacts/compare.R")
out <- "39_contact_reviews/tables"
ref <- "../reviews/synthesis_partner_check/results"
primary <- "38_gene_contacts/tables"
checks <- list()
files <- list("paired_support.tsv" = c("selection", "matching", "favored"),
              "paired.tsv.gz" = c("selection", "matching", "favored", "target", "metric"),
              "assignments.tsv.gz" = c("assignment", "arm", "triple"),
              "exact.tsv" = c("selection", "matching", "favored", "target"))
for (file in names(files)) {
    x <- fread(file.path(out, file))
    y <- fread(file.path(ref, file))
    stopifnot(setequal(names(x), names(y)))
    if (file == "exact.tsv") for (d in list(x, y)) d[, significant := lower > 0 | upper < 0]
    if (file == "paired.tsv.gz") for (d in list(x, y)) d[, significant := genomic_lo > 0 | genomic_hi < 0]
    checks[[file]] <- check_columns(x, y, file, files[[file]],
        tolerance = if (file == "assignments.tsv.gz") 1e-12 else 1e-10, relative = 1e-12,
        exact = c("n", "nchr", "genes", "partners", "central_bins"))
}
# Independently construct both 1.5-fold directions on one row key.
g <- readRDS(file.path(primary, "grid.rds"))
t <- readRDS(file.path(primary, "triples.rds"))
pools <- fread(file.path(primary, "libraries.tsv"))[9:16]
stopifnot(identical(pools$sex, rep(c("female", "female", "male", "male"), 2)),
          identical(pools$condition, rep(c("control", "mutant"), each = 4)), all(pools$batch == rep(1:2, 4)))
mean_contact <- function(side) Reduce("+", t[, paste0("P13_ctrl_M", 1:3, "_ice_area_", side), with = FALSE]) / 3
same <- mean_contact("same")
other <- mean_contact("other")
selected <- t[, .(focal, partner, chrom, center, same, other, row = .I)]
selected[, favored := ifelse(mean_contact("same") > 1.5 * mean_contact("other"), 1L,
                      ifelse(mean_contact("other") > 1.5 * mean_contact("same"), -1L, 0L))]
selected <- selected[favored != 0]
selected[, gap := abs(center - same)]
stopifnot(all(selected$same + selected$other == 2L * selected$center))
counts <- selected[, .(n1 = sum(favored == 1L), n2 = sum(favored == -1L)), by = .(focal, partner, gap)]
counts <- counts[n1 > 0 & n2 > 0]
counts[, size := .N, by = focal]
items <- counts[selected, on = .(focal, partner, gap), nomatch = NULL]
items[, weight := 1 / (size * ifelse(favored == 1, n1, n2))]
stopifnot(uniqueN(items$focal) == 237L, sum(items$favored == 1) == 8817L,
    sum(items$favored == -1) == 6457L, all(abs(items[, sum(weight), by = .(focal, favored)]$V1 - 1) < 1e-12))
saved <- readRDS(file.path(out, "paired_weights/strong_lag.rds"))
for (arm in c("same", "other")) {
    sign <- if (arm == "same") 1 else -1
    entries <- items[favored == sign, .(row, weight)]
    checks[[arm]] <- check_columns(saved$arms[[arm]], entries, paste("strong", arm), "row", tolerance = 1e-14)
}
# Compute weighted rank correlations from tied values grouped by score.
# This portable calculation does not call either primary scoring function.
gain <- function(x, w) {
    ranks <- apply(x, 2, function(v) {
        unique <- sort(unique(v))
        mass <- as.vector(rowsum(w, match(v, unique)))
        (cumsum(mass) - mass / 2)[match(v, unique)]
    })
    covariance <- cov.wt(ranks, wt = w, method = "ML")$cov
    corr <- covariance[1, 2:3] / sqrt(covariance[1, 1] * diag(covariance)[2:3])
    corr[1] - corr[2]
}
indices <- lapply(c("center", "same", "other"), function(key) {
    coords <- data.table(chrom = items$chrom, start = items[[key]] * 5000L)
    g[coords, on = .(chrom, start), which = TRUE]
})
stopifnot(all(g$gene[indices[[1]]] == items$focal), all(g$gene[indices[[2]]] == items$focal),
          all(g$gene[indices[[3]]] == items$partner))
get_mark <- function(id) as.matrix(g[, paste0(id, 8:15), with = FALSE])
h <- get_mark("H")
outcomes <- list(F = h / (h + get_mark("M")) * 100, T = get_mark("T"))
recovered <- list()
for (mark in names(outcomes)) {
    rates <- outcomes[[mark]]
    change <- rates[, 5:8] - rates[, 1:4]
    y <- .5 * (change[, 1:2] + change[, 3:4])
    result <- list()
    for (side in c("same", "other")) {
        sign <- if (side == "same") 1 else -1
        result[[side]] <- vapply(c("none", paste0("chr", 1:19)), function(ch) {
            ok <- items$favored == sign & items$chrom != ch
            mean(vapply(1:2, function(batch) {
                x <- cbind(y[indices[[1]][ok], batch], y[indices[[2]][ok], 3L - batch], y[indices[[3]][ok], 3L - batch])
                gain(x, items$weight[ok])
            }, numeric(1)))
        }, numeric(1))
    }
    result$difference <- result$same - result$other
    recovered[[mark]] <- result
}
recovered$FminusT <- Map("-", recovered$F, recovered$T)
rows <- list()
for (mark in names(recovered)) for (side in names(recovered[[mark]])) {
    values <- recovered[[mark]][[side]]
    h <- qt(.975, 18) * sqrt(18 * mean((values[-1] - mean(values[-1]))^2))
    rows[[paste(side, mark)]] <- data.table(target = mark, favored = side,
                                            estimate = values[1], lower = values[1] - h, upper = values[1] + h)
}
portable <- rbindlist(rows)
write_precise(portable, "verification/contacts/39f_portable.tsv")
q <- fread(file.path(out, "exact.tsv"))
checks$independent <- check_columns(q[selection == "strong" & matching == "lag" & target %in% names(recovered)],
    portable, "portable intervals", c("target", "favored"), tolerance = 1e-9)
plot <- fread(file.path(out, "comparison_plot.tsv"))
checks$plot <- check_columns(plot, portable, "plot estimates", c("target", "favored"), tolerance = 1e-9)
write_comparisons(checks, "39ef_matched.tsv")
