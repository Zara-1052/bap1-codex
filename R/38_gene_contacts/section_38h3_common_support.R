# 38_gene_contacts/section_38h3_common_support.R
# Does the top group simply have more range in local acetylation?
# Unit  one gene with two local activity means and a contrast per DNA pool
# Inputs  38f positions and 38h1 gene rankings and local profiles
# Outputs  tables/scale_exposures.rds, scale_overlap.tsv, fifth_samples.tsv.gz,
#          support_membership.tsv.gz
# Working directory  research/R. Rscript 38_gene_contacts/section_38h3_common_support.R

source("38_gene_contacts/scale_fifths.R")
out <- gene_table_dir
material <- scale_materials()
bins <- material$bins
pools <- material$pools
genes <- gene_fifths(bins)
index <- genes$index
panel <- genes$genes
ages <- c("P12", "adult", "interaction")
references <- c(two_scores, "adult_gc")
scores <- c("ac20", "P21ratio", "c_adult_ac", "d_adult_ac", "d_adult_ub", "d_adult_atac")
widths <- c(.05, .1, .2)
outcomes <- c("T", "M", "H", "F")

# 38h.8  Locate the top expression fifth independently of H3K27ac -------------
# The external RNA value is constant within a gene. Keep the same arithmetic
# as the histone ranking to expose the denominator at every step.
rna <- as.vector(by_gene_sum(bins$adult_gc * (1 / genes$n[index]), index))
rna_rank <- rank(rna, ties.method = "first")
top_rna <- rna_rank > length(rna) - length(rna) %/% 5L
stopifnot(min(rna[top_rna]) > max(rna[!top_rna]))
print(table(top_ac20 = panel$ac20_q == 5L, top_RNA = top_rna))

# 38h.9  Preserve both local levels, beyond the high-minus-low gap ----------
# Each gene has separate IP and input measurements and its own 16-pool
# profiles. The eligible gene fifth and local ranking may come from
# different references, so the two sets of decisions remain separate.
gene_profiles <- function(local) {
    prior <- readRDS(file.path(out, "fifth_profiles", paste0(local, "_equal.rds")))
    tails <- prior$weights
    signals <- list()
    measurements <- list()
    for (side in c("high", "low")) {
        for (score in scores) {
            signals[[paste0(side, "_", score)]] <- as.vector(by_gene_sum(bins[[score]] * tails[, side], index))
        }
        for (mark in outcomes) {
            measurements[[paste0(side, "_", mark)]] <- prior$levels[[mark]][[side]]
        }
    }
    for (mark in outcomes) {
        measurements[[paste0("difference_", mark)]] <- prior$levels[[mark]]$high - prior$levels[[mark]]$low
        measurements[[paste0("all_", mark)]] <- by_gene_sum(material$dna[[mark]] * (1 / genes$n[index]), index)
    }
    exposure <- as.data.table(signals)
    exposure[, rna := rna]
    exposure[, log_n := log(genes$n)]
    exposure[, gene_signal := panel[[local]]]
    list(exposure = exposure, measurements = measurements)
}
main <- gene_profiles("ac20")
print(main$exposure[, .(genes = .N, high = mean(high_ac20), low = mean(low_ac20),
    gap = mean(high_ac20 - low_ac20)), by = .(fifth = panel$ac20_q)][order(fifth)])

# 38h.10  Balance two scores at once ----------------------------------------
# Two genes can share a high value but start from different low values.
# Group them by both levels. A cell with a and b genes contributes min(a,b)
# total votes to each group. A single large cell can still dominate.
support_weights <- function(exposure, local, top, other, width) {
    cell <- data.table(gene = panel$gene,
        high = floor(exposure[[paste0("high_", local)]] / width),
        low = floor(exposure[[paste0("low_", local)]] / width),
        top = top, other = other)
    cell[, n_top := sum(top), by = .(high, low)]
    cell[, n_other := sum(other), by = .(high, low)]
    cell[, mass := pmin(n_top, n_other)]
    cell[, wt_top := top * mass / pmax(1, n_top)]
    cell[, wt_other := other * mass / pmax(1, n_other)]
    balance <- cell[, .(difference = sum(wt_top) - sum(wt_other)), by = .(high, low)]
    stopifnot(max(abs(balance$difference)) < 1e-9)
    cell
}
example <- support_weights(main$exposure, "ac20", panel$ac20_q == 5L, panel$ac20_q != 5L, .1)
print(example[mass > 0][order(-mass)][1:6])

# 38h.11  One estimate per independent pool --------------------------------
# Save the direct top-minus-comparator contrast as well as each group mean.
pool_fields <- function(mu) {
    fit <- pool_contrasts(mu)
    result <- list()
    for (age in ages) {
        one <- fit[stage == age]
        result[[age]] <- one$estimate
        result[[paste0(age, "_lo")]] <- one$estimate - one$radius
        result[[paste0(age, "_hi")]] <- one$estimate + one$radius
    }
    as.data.table(result)
}
summarize_groups <- function(profile, a, b, labels, local) {
    stopifnot(!any(a * b > 0), sum(a) > 0, sum(b) > 0)
    comparisons <- list(top = a / sum(a), other = b / sum(b), top_minus_other = a / sum(a) - b / sum(b))
    rows <- list()
    for (name in names(comparisons)) {
        w <- comparisons[[name]]
        info <- data.table(which = name, top_n = sum(a > 0), other_n = sum(b > 0),
            top_neff = sum(a)^2 / sum(a^2), other_neff = sum(b)^2 / sum(b^2), mass = min(sum(a), sum(b)))
        f <- as.data.table(as.list(as.vector(crossprod(w, as.matrix(profile$exposure)))))
        setnames(f, names(profile$exposure))
        f[, signal_gap := get(paste0("high_", local)) - get(paste0("low_", local))]
        for (mark in c("H", "F", "T", "M")) {
            levels <- function(side) {
                as.vector(crossprod(w, profile$measurements[[paste0(side, "_", mark)]]))
            }
            change <- function(v) mean(v[13:16]) - mean(v[9:12])
            obs <- levels("difference")
            estimates <- pool_fields(obs)
            estimates[, adult_high := change(levels("high"))]
            estimates[, adult_low := change(levels("low"))]
            estimates[, P12_ctrl := mean(obs[1:4])]
            estimates[, P12_mut := mean(obs[5:8])]
            estimates[, adult_ctrl := mean(obs[9:12])]
            estimates[, adult_mut := mean(obs[13:16])]
            rows[[paste(name, mark)]] <- cbind(labels, info, mark = mark, estimates, f)
        }
    }
    rbindlist(rows)
}

# 38h.12  Replicate the matching for the top versus fourth and remaining ----
# Unmatched full groups are reported once at width .1. The common rows
# isolate selection on overlapping scores before applying the cell weights.
balance <- levels_by_group <- profiles <- assignments <- list()
for (local in two_scores) {
    profile <- if (local == "ac20") main else gene_profiles(local)
    profiles[[local]] <- cbind(profile$exposure, gene = panel$gene, local = local, top_RNA = top_rna)
    for (ranking in references) {
        fifths <- if (ranking == "adult_gc") 1 + 4 * top_rna else panel[[paste0(ranking, "_q")]]
        displayed <- if (ranking == "adult_gc") c(-1L, 5L) else c(-1L, 1:5)
        for (fifth in displayed) {
            subset <- if (fifth == -1L) fifths < 5L else fifths == fifth
            for (quantity in names(profile$measurements)) {
                mu <- colMeans(profile$measurements[[quantity]][subset, , drop = FALSE])
                label <- data.table(local = local, gene_rank = ranking, fifth = fifth,
                    genes = sum(subset), bins = sum(genes$n[subset]), quantity = quantity,
                    sample_id = pools$sample_id, mean = mu)
                levels_by_group[[paste(local, ranking, fifth, quantity)]] <- cbind(label, pool_fields(mu))
            }
        }
        groups <- list(remaining = fifths < 5L, next_group = fifths == 4L)
        names(groups)[2] <- "next"
        for (opponent in names(groups)) {
            other <- groups[[opponent]]
            if (!any(other)) next
            for (width in widths) {
                cell <- support_weights(profile$exposure, local, fifths == 5L, other, width)
                key <- paste(local, ranking, opponent, width)
                labels <- data.table(local = local, gene_rank = ranking, comparator = opponent, width = width)
                assignments[[key]] <- cbind(labels, cell)
                options <- list(common = list(cell$top & cell$mass > 0, cell$other & cell$mass > 0),
                                weighted = list(cell$wt_top, cell$wt_other))
                if (width == .1) options <- c(list(full = list(cell$top, cell$other)), options)
                for (method in names(options)) {
                    weights <- options[[method]]
                    balance[[paste(key, method)]] <- summarize_groups(profile, weights[[1]], weights[[2]],
                        cbind(labels, match = method), local)
                }
            }
        }
        cat("Local bins ranked by", local, "and genes by", ranking, "\n")
    }
}
results <- rbindlist(balance)
samples <- rbindlist(levels_by_group)
print(results[width == .1 & mark == "H" & comparator == "remaining" & local == "ac20" & gene_rank == "ac20",
              .(match, which, top_n, other_n, top_neff, other_neff, signal_gap, adult, adult_lo, adult_hi)])
write_precise(results, file.path(out, "scale_overlap.tsv"))
write_precise(samples, file.path(out, "fifth_samples.tsv.gz"))
write_precise(rbindlist(assignments), file.path(out, "support_membership.tsv.gz"))
saveRDS(rbindlist(profiles), file.path(out, "scale_exposures.rds"))
cat("Saved all matched groups, weights and library values in", out, "\n")
