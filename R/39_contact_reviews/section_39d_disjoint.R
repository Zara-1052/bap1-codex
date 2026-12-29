# 39_contact_reviews/section_39d_disjoint.R
# Does reusing genes or low coverage account for the same-gene advantage?
# Unit  one random triplet per directed gene pair, with no gene used twice
# Inputs  38c and 38n grid, 39a effective read depth and adult pool key
# Outputs  tables/support.tsv, draws.tsv.gz, first_draw.tsv.gz, draw_summary.tsv,
#          disjoint_draws.rds and disjoint_eligibility.rds
# Working directory  research/R. Rscript 39_contact_reviews/section_39d_disjoint.R
#
# These 128 samples are a sensitivity to which genes were paired. They all
# reuse the same experimental libraries. Quantiles of draws are descriptive.

source("39_contact_reviews/partner_data.R")
source("shared/formats.R")
out <- review_dir
study <- partner_population("grid")
d <- study$rows
values <- study$values
seed <- 84127L
draws <- 128L
np <- reticulate::import("numpy", convert = FALSE)
rng <- np$random$default_rng(seed)

# 39d.1  Separate contact screens from precision and footprint requirements -
# The original random sample used P13 balanced patches and direct ratios.
# On these patches the direct and normalized threshold rules agree.
young <- partner_scores(d)
old <- partner_scores(d, age = "adult")
all <- rep(TRUE, nrow(d))
selections <- list(all = all, same = young$same > young$other, other = young$other > young$same,
    same_1.5 = young$same > 1.5 * young$other, other_1.5 = young$other > 1.5 * young$same,
    other_2 = young$other > 2 * young$same,
    other_repeat = young$other > young$same & old$other > old$same,
    same_repeat = young$same > young$other & old$same > old$other)
restrictions <- list(plain = all, inside15 = d$inside15, min25 = d$min_cg >= 25L,
    equal_sites = d$max_cg <= 2 * d$min_cg, coverage = d$min_dep >= 200, min20pct = d$min_modified >= 20)
restrictions$combined <- Reduce("&", restrictions)

# 39d.2  Draw one eligible observation uniformly per ordered gene pair -------
# The NumPy engine supplies the same integer draws and permutations used
# by the review. Sorting, choice of sample unit and exclusions are in R.
# Accept candidates in random order only if *both* genes are still unused.
disjoint_sample <- function(rows, n, generator) {
    order <- order(d$focal[rows], d$partner[rows], seq_along(rows), method = "radix")
    a <- d$focal[rows[order]]
    b <- d$partner[rows[order]]
    first <- c(1L, which(diff(a) != 0L | diff(b) != 0L) + 1L)
    count <- diff(c(first, length(rows) + 1L))
    possible <- np$array(as.integer(count), dtype = "int64")
    selections <- vector("list", n)
    for (j in seq_len(n)) {
        offset <- as.integer(array_from_file(generator$integers(possible)))
        proposed <- np$array(first + offset, dtype = "int64")
        priority <- as.integer(array_from_file(generator$permutation(proposed)))
        seen <- logical(1L + max(a, b))
        keep <- logical(length(priority))
        for (i in seq_along(priority)) {
            k <- priority[i]
            if (seen[a[k] + 1L] || seen[b[k] + 1L]) next
            seen[a[k] + 1L] <- seen[b[k] + 1L] <- TRUE
            keep[i] <- TRUE
        }
        selected <- rows[order[priority[keep]]]
        stopifnot(!anyDuplicated(c(d$focal[selected], d$partner[selected])))
        selections[[j]] <- selected
    }
    selections
}

# 39d.3  Each accepted gene now has the same weight -------------------------
# Recompute ranks within the drawn sample for all six readouts. Compare
# with the weighted version on the first draw as a separate check.
one_draw <- function(index, number) {
    stats <- matrix(NA_real_, length(labels), 4L, dimnames = list(labels, c("same", "other", "gap", "closer")))
    for (mark in labels) {
        both <- vapply(1:2, function(batch) {
            x <- cross_triplet(values, index, batch, mark)
            r <- cor(x, method = "spearman")[1, 2:3]
            win <- .5 + .5 * sign(abs(x[, 1] - x[, 3]) - abs(x[, 1] - x[, 2]))
            c(r[1], r[2], r[1] - r[2], mean(win))
        }, numeric(4))
        stats[mark, ] <- rowMeans(both)
        if (number == 0L) {
            expected <- partner_average(values, index, rep(1, length(index)), mark)
            stopifnot(max(abs(stats[mark, ] - expected[c("rho_same", "rho_other", "rho_gap", "closer")])) < 1e-9)
        }
    }
    fields <- as.vector(outer(colnames(stats), rownames(stats), function(term, key) paste(key, term, sep = "_")))
    data.table(draw = number, n = length(index), n_chr = uniqueN(d$chrom[index]),
        F_minus_T = stats["F", "gap"] - stats["T", "gap"], H_minus_T = stats["H", "gap"] - stats["T", "gap"],
        as.data.table(setNames(as.list(as.vector(t(stats))), fields)))
}
summaries <- probabilities <- first <- all_draws <- eligibility <- records <- list()
for (group in names(selections)) {
    rules <- if (group %in% c("other_2", "other_repeat", "same_repeat")) c("plain", "inside15") else names(restrictions)
    for (condition in rules) {
        key <- paste(group, condition)
        rows <- which(selections[[group]] & restrictions[[condition]])
        stopifnot(length(rows) > 0L)
        eligibility[[key]] <- rows
        selected <- d[rows]
        w <- review_weight(selected$focal)
        eligible <- data.table(group, condition, n = nrow(selected), focal = uniqueN(selected$focal),
             others = uniqueN(selected$partner), edges = uniqueN(selected, by = c("focal", "partner")),
             centers = uniqueN(selected, by = c("chrom", "center")), mean_kb = 5 * weighted.mean(selected$steps, w))
        for (mark in labels) {
            gap <- partner_average(values, rows, w, mark)["rho_gap"]
            set(eligible, j = mark, value = unname(gap))
        }
        eligible[, F_minus_T := F - T]
        summaries[[key]] <- eligible
        if (!condition %in% c("plain", "inside15", "combined")) next

        # Draws with fewer than 25 retained pairs were not summarized.
        choices <- disjoint_sample(rows, draws, rng)
        records[[key]] <- choices
        qualifying <- which(lengths(choices) >= 25L)
        if (!length(qualifying)) next
        if (1L %in% qualifying) {
            first[[key]] <- cbind(d[choices[[1]], .(chrom, center, same, other, focal, partner)],
                                  group = group, condition = condition)
        }
        scores <- rbindlist(lapply(qualifying, function(j) one_draw(choices[[j]], j - 1L)))
        all_draws[[key]] <- cbind(scores, group = group, condition = condition)
        for (metric in setdiff(names(scores), "draw")) {
            x <- scores[[metric]]
            p <- quantile(x, c(.05, .5, .95), names = FALSE)
            probabilities[[paste(key, metric)]] <- data.table(group, condition, metric, draws = length(x),
                minimum = min(x), p05 = p[1], median = p[2], p95 = p[3], maximum = max(x), positive = sum(x > 0))
        }
        cat(key, length(rows), "available triplets. Median draw", median(scores$n),
            "pairs, share gap", median(scores$F_gap), "total gap", median(scores$T_gap), "\n")
    }
}
saveRDS(records, file.path(out, "disjoint_draws.rds"))
saveRDS(eligibility, file.path(out, "disjoint_eligibility.rds"))
write_precise(rbindlist(summaries), file.path(out, "support.tsv"))
write_precise(rbindlist(all_draws), file.path(out, "draws.tsv.gz"))
fwrite(rbindlist(first), file.path(out, "first_draw.tsv.gz"), sep = "\t")
write_precise(rbindlist(probabilities), file.path(out, "draw_summary.tsv"))
cat("Saved disjoint draws and all ordered selections in", out, "\n")
