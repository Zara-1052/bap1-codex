# Rscript verification/contacts/check_38m34.R
# Exact geometry, rank membership and RNA availability. 1e-10 absolute +
# 5.01e-12 relative for the 12-digit summaries and covariates. Rebuild the
# eight plot intervals by direct QR with an intercept. Compare them within
# the review's original 1e-9 absolute criterion. No input to the R analysis
# depends on this comparison or the old summary table.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- gene_table_dir
ref <- "../reviews/synthesis_gene_check/results"
checks <- list()
for (file in c("mirror_covariates.tsv", "mirror_test.tsv", "figure_points.tsv")) {
    a <- fread(file.path(out, file))
    b <- fread(file.path(ref, file))
    key <- if (file == "mirror_test.tsv") c("metric", "split", "model") else c("chrom", "peak")
    checks[[file]] <- check_columns(a, b, file, key, tolerance = 1e-10, relative = 5.01e-12,
        exact = c("n_anchor", "n_pairs", "n", "size_focal", "size_other"))
}
# Read all recorded research file identities, preserving any changed input
# separately from the scientific check.
registered <- list.files(ref, pattern = "_inputs.tsv$", full.names = TRUE)
manifest <- unique(rbindlist(lapply(registered, fread))[root == "research"])
manifest[, observed := vapply(file.path("..", path), digest::digest, "", file = TRUE, algo = "sha256")]
manifest[, match := observed == sha256]
fwrite(manifest, "verification/contacts/38m_original_inputs.tsv", sep = "\t")
print(manifest[, .N, by = match])
stopifnot(all(manifest$match))

# Reconstruct the chemistry identity from the H fraction, independently of
# the methylated share used in 38l2.
readout <- function(d, name, offset) {
    get_values <- function(key) as.matrix(d[, paste0(name, key, offset + 0:7), with = FALSE])
    H <- get_values("H")
    S <- H + get_values("M")
    F <- 100 * H / S
    F[S <= 0] <- NA_real_
    delta <- function(u) u[, 5:8] - u[, 1:4]
    half <- function(u) (u[, 5:8] + u[, 1:4]) / 200
    dH <- delta(H)
    amount <- delta(S) * half(F)
    composition <- delta(F) * half(S)
    stopifnot(max(abs(dH - amount - composition), na.rm = TRUE) < 1e-11)
    list(H = dH, F = delta(F), amount = amount, composition = composition)
}
d <- readRDS(file.path(out, "direct_regions.rds"))[test == "all"]
a <- d[arm == "inside"][order(gene)]
b <- d[arm == "rest"][order(gene)]
stopifnot(identical(a$gene, b$gene), nrow(a) == 2351L)
x <- readout(a, "", 0L)
y <- readout(b, "", 0L)
young <- readout(a, "P", 0L)$H - readout(b, "P", 0L)$H
adult <- x$H - y$H
ages <- fread(file.path(out, "development.tsv"))[test == "all" & metric == "H" & where == "difference"]
checks$age <- check_columns(ages, data.table(stage = c("P12", "adult", "interaction"),
    mean = c(mean(young), mean(adult), mean(adult) - mean(young))), "age shifts from direct arms", "stage",
    tolerance = 1e-9)
defined <- rowSums(!is.finite(x$F + y$F)) == 0L
signs <- rowMeans(x$H) > 0 & rowMeans(y$H) < 0
repeated <- function(j) rowMeans(x$H[, j]) > 0 & rowMeans(y$H[, j]) < 0
stopifnot(sum(defined) == 2237L, sum(signs) == 819L, sum(rowMeans(x$H) < 0 & rowMeans(y$H) > 0) == 149L,
          sum(repeated(c(1, 3)) & repeated(c(2, 4))) == 502L,
          sum(signs & defined & rowMeans(x$F) < 0 & rowMeans(y$F) < 0) == 505L)
geography <- fread(file.path(out, "geography.tsv"))[test == "all" & subset == "defined"]
for (side in c("inside", "rest")) {
    arms <- if (side == "inside") x else y
    target <- data.table(metric = c("H_amount", "H_composition"),
        mean = c(mean(arms$amount[defined, ]), mean(arms$composition[defined, ])))
    checks[[side]] <- check_columns(geography[arm == side & metric %in% target$metric],
        target, paste(side, "H decomposition"), "metric", tolerance = 1e-10)
}

# Exact geometric tests and measured share values.
m <- readRDS(file.path(out, "direct_mirror.rds"))
covars <- fread(file.path(out, "mirror_covariates.tsv"))
anchors <- fread(file.path(out, "mirror_anchors.tsv.gz"))
pairs <- fread(file.path(out, "mirror_pairs.tsv.gz"))
centers <- anchors[, .(mean_pos = mean(anchor)), by = peak]
stopifnot(!anyDuplicated(m$peak), !anyDuplicated(c(m$focal, m$other)), identical(covars$peak, m$peak))
targets <- m[pairs, on = .(chrom, peak)]
stopifnot(all(abs(targets$same + targets$neighbor - 2 * centers$mean_pos[match(targets$peak, centers$peak)]) <= 100.000001),
    all(targets$same >= targets$focal_start & targets$same < targets$focal_end),
    all(targets$neighbor >= targets$other_start & targets$neighbor < targets$other_end),
    all((targets$same - targets$center) * (targets$neighbor - targets$center) < 0))
share <- lapply(c("anchor_", "same_", "neighbor_"), function(k) readout(m, k, 8L)$F)
valid <- rowSums(!is.finite(Reduce("+", share))) == 0L
stopifnot(identical(valid, covars$all_defined), sum(valid) == 746L)
plot <- fread(file.path(out, "figure_points.tsv"))
for (j in 1:3) {
    d <- share[[j]][valid, ]
    x <- data.table(peak = m$peak[valid], batch1 = rowMeans(d[, c(1, 3)]), batch2 = rowMeans(d[, c(2, 4)]))
    label <- c("anchor", "same", "neighbor")[j]
    setnames(x, c("batch1", "batch2"), paste0(label, 1:2))
    checks[[label]] <- check_columns(plot, x, paste(label, "plot changes"), "peak", tolerance = 1e-10)
}
# Recompute simple estimates in the original portable check for four masks.
screen <- fread(file.path(out, "mirror_test.tsv"))[metric == "F"]
subsets <- list(valid = valid, n25 = valid & covars$n25, both_measured = valid & covars$both_measured,
                close_expression = valid & covars$close_RNA)
for (name in names(subsets)) for (j in 1:2) {
    use <- subsets[[name]]
    s <- c("B1_B2", "B2_B1")[j]
    x <- rowMeans(share[[1]][use, c(j, j + 2)])
    measured <- vapply(share[2:3], function(y) cor(x, rowMeans(y[use, c(3 - j, 5 - j)]), method = "spearman"), numeric(1))
    expected <- data.table(n = sum(use), same = measured[1], neighbor = measured[2], gap = measured[1] - measured[2])
    checks[[paste(name, s)]] <- check_columns(screen[split == s & model == name], expected,
        paste("portable", name, s), exact = "n", tolerance = 1e-10)
}

# Independently reconstruct all eight forest intervals on the displayed
# membership, ranking each column afresh at each chromosome omission.
project <- function(values) {
    ranks <- apply(values, 2L, rank)
    nuisance <- cbind(1, ranks[, -(1:3), drop = FALSE])
    decomposition <- qr(nuisance)
    stopifnot(decomposition$rank == ncol(nuisance))
    q <- qr.Q(decomposition)
    target <- ranks[, 1:3]
    e <- target - q %*% crossprod(q, target)
    score <- sweep(e, 2L, sqrt(colSums(e^2)), "/")
    r <- crossprod(score[, 1], score[, 2:3])
    r[1] - r[2]
}
forest <- fread(file.path(out, "mirror_plot_intervals.tsv"))
core <- c("tpm_focal", "tpm_other", "size_focal", "size_other", "n_anchor", "n_pairs", "mean_radius",
    unlist(lapply(c("anchor", "same", "neighbor"), function(x) paste0(x, "_", c("P12_T", "P12_H", "tss_bp", "atac")))))
qr_records <- list()
for (k in seq_len(nrow(forest))) {
    record <- forest[k]
    design <- switch(record$model, valid = character(), all_controls_partial = core,
        close_expression = character(), RNA_change_partial = c(core, "lfc_focal", "lfc_other"))
    use <- switch(record$model, valid = valid, all_controls_partial = valid & covars$RNA_ok,
        close_expression = valid & covars$close_RNA, RNA_change_partial = valid & covars$RNA_ok & covars$both_lfc)
    j <- if (record$split == "B1_B2") 1L else 2L
    target <- cbind(rowMeans(share[[1]][use, c(j, j + 2)]), rowMeans(share[[2]][use, c(3 - j, 5 - j)]),
                    rowMeans(share[[3]][use, c(3 - j, 5 - j)]))
    if (length(design)) target <- cbind(target, as.matrix(covars[use, ..design]))
    chrom <- m$chrom[use]
    score <- project(target)
    reduced <- vapply(autosomes, function(ch) project(target[chrom != ch, , drop = FALSE]), numeric(1))
    h <- qt(.975, 18) * sqrt(18 * mean((reduced - mean(reduced))^2))
    qr_records[[k]] <- data.table(model = record$model, split = record$split, n = sum(use),
                                  gap = score, genome_lo = score - h, genome_hi = score + h)
}
checks$forest <- check_columns(forest, rbindlist(qr_records), "independent QR forest intervals",
                              c("model", "split"), tolerance = 1e-9, exact = "n")
example <- fread(file.path(out, "mirror_plot_example.tsv"))
stopifnot(example$peak == 23382, example$n_anchor == 52, example$n_pairs == 86,
          example$focal_name == "Prep", example$other_name == "Popdc3")
coordinates <- fread(file.path(out, "mirror_plot_CpGs.tsv"))
stopifnot(all(coordinates$pos[coordinates$arm == "Same gene"] == pairs[peak == example$peak, same]),
          all(coordinates$pos[coordinates$arm == "Other gene"] == pairs[peak == example$peak, neighbor]),
          all(coordinates$pos[coordinates$arm == "Gain peak"] == anchors[peak == example$peak, anchor]))
write_comparisons(checks, "38m34_mirror_estimates.tsv")
