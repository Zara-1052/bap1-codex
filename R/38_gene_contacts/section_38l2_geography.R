# 38_gene_contacts/section_38l2_geography.R
# Do paired changes survive different cutoffs, strands and read weighting?
# Unit  one gene's disjoint inside and outside arms, with a fixed pool contrast
# Inputs  38k1 grouped and 38l1 independently counted site summaries
# Outputs  tables/{site_checks,geography,same_gene_share,recurrence}.tsv and
#          review_gene_membership.tsv.gz
# Working directory  research/R. Rscript 38_gene_contacts/section_38l2_geography.R

source("38_gene_contacts/review_changes.R")
out <- gene_table_dir
direct <- readRDS(file.path(out, "direct_regions.rds"))
grouped <- readRDS(file.path(out, "paired_genes.rds"))
by_fold <- list(all = 1:4, "1" = c(1, 3), "2" = c(2, 4))
contrast_names <- c("F1", "F2", "M1", "M2")
tests <- unique(direct[, .(test, fold)])
complete_tests <- c("all", "THearly", "body", "outside_ATAC", "versus_below", "ATAC")
paired_tests <- c("THearly", "body", "versus_below", "ATAC")
sign_floor <- 1e-10

# 38l.3  Separate count precision from changes in the tested population -----
# The independent readout uses double precision from the start. Match
# denominators and exact arms to 38k before comparing any effects.
checks <- list()
for (i in seq_len(nrow(tests))) {
    condition <- tests[i]
    if (condition$test == "all_gains") next
    x <- direct[condition, on = .(test, fold)]
    y <- grouped[x, on = .(gene, arm, test, fold)]
    stopifnot(nrow(x) == nrow(y), !anyNA(y$den), all(x$sites == y$den))
    measured <- paired_fields(x)
    changes <- chemical_changes(measured)
    values <- changes[!startsWith(names(changes), "H_")]
    for (mark in c("M", "H", "T")) values[[paste0("control_", mark)]] <- measured[[mark]][, 1:4]
    assignments <- by_fold[[condition$fold]]
    for (key in names(values)) {
        estimate <- pool_mean(values[[key]][, assignments, drop = FALSE])
        stopifnot(identical(is.finite(estimate), is.finite(y[[key]])))
        error <- abs(estimate - y[[key]])
        valid <- is.finite(estimate)
        checks[[paste(i, key)]] <- cbind(condition, metric = key, arms = nrow(x),
            compared = sum(valid), max_abs = max(error[valid]))
    }
}
precision <- rbindlist(checks)
print(precision[which.max(max_abs)])
write_precise(precision, file.path(out, "site_checks.tsv"))

# 38l.4  Recheck the unrestricted arms among the same eligible genes --------
# The all_gains test includes previously excluded peaks. The independent
# read-weighted estimates exist only for the primary all-site choice.
primary <- same_genes(direct[test == "all"])
review_groups <- function(x, test) {
    a <- x$inside
    b <- x$rest
    masks <- list(all = rep(TRUE, nrow(a)))
    if (test %in% complete_tests) {
        assignments <- by_fold[[a$fold[1]]]
        typed <- function(z) complete_values(chemical_changes(paired_fields(z))$F[, assignments, drop = FALSE])
        masks$defined <- typed(a) & typed(b)
    }
    if (test == "all") {
        masks$min100 <- a$min_typed >= 100 & b$min_typed >= 100
        masks$sites25 <- a$sites >= 25 & b$sites >= 25
        masks$read_weighted <- masks$all
        masks$forward <- a$strand == "+"
        masks$reverse <- a$strand == "-"
    }
    if (test %in% paired_tests) masks$same_gene_unrestricted <- masks$all
    masks
}

eligible_measures <- function(z, use, assignments, prefix) {
    measured <- paired_fields(z, prefix)
    values <- chemical_changes(measured)
    values$control_T <- measured$T[, 1:4]
    values$control_H <- measured$H[, 1:4]
    if (prefix == "") {
        early <- paired_fields(z, "P")
        changes <- chemical_changes(early)
        for (mark in c("H", "T", "M")) values[[paste0("P12_", mark)]] <- changes[[mark]]
        values$P12_control_T <- early$T[, 1:4]
        values$P12_control_H <- early$H[, 1:4]
    }
    subset <- lapply(values, function(v) v[use, assignments, drop = FALSE])
    subset[vapply(subset, function(v) all(is.finite(v)), logical(1))]
}

# 38l.5  A genomic interval drops a chromosome at a time --------------------
# For the adult change also compare the four sex by batch contrasts. A
# held-out batch has only two such changes, so it uses one residual df.
summarize_changes <- function(x, chrom, labels, key, arm, j) {
    per_pool <- colMeans(x)
    per_gene <- pool_mean(x)
    interval <- genome_mean(per_gene, chrom)
    result <- cbind(labels, data.table(arm = arm, n = length(per_gene), metric = key,
        median = median(per_gene), positive = sum(per_gene > 0), negative = sum(per_gene < 0),
        mean = interval[1], ge_lo = interval[2], ge_hi = interval[3]))
    if (!startsWith(key, "P12") && !grepl("control", key)) {
        h <- qt(.975, length(per_pool) - 1) * sd(per_pool) / sqrt(length(per_pool))
        result[, c("pool_lo", "pool_hi") := .(mean(per_pool) - h, mean(per_pool) + h)]
        result[, (contrast_names[j]) := as.list(per_pool)]
    }
    result
}
results <- counts <- membership <- list()
for (i in seq_len(nrow(tests))) {
    condition <- tests[i]
    paired <- same_genes(direct[condition, on = .(test, fold)])
    masks <- review_groups(paired, condition$test)
    j <- by_fold[[condition$fold]]
    for (name in names(masks)) {
        use <- masks[[name]]
        arms <- paired
        if (name == "same_gene_unrestricted") {
            idx <- match(paired$inside$gene, primary$inside$gene)
            stopifnot(!anyNA(idx))
            arms <- lapply(primary, function(z) z[idx])
        }
        prefix <- if (name == "read_weighted") "read_" else ""
        x <- eligible_measures(arms$inside, use, j, prefix)
        y <- eligible_measures(arms$rest, use, j, prefix)
        chrom <- arms$inside$chrom[use]
        labels <- cbind(condition, subset = name)
        membership[[paste(i, name)]] <- cbind(labels, gene = arms$inside$gene, used = use)
        for (key in intersect(names(x), names(y))) {
            measured <- list(inside = x[[key]], rest = y[[key]], difference = x[[key]] - y[[key]])
            for (arm in names(measured)) {
                results[[paste(i, name, key, arm)]] <- summarize_changes(measured[[arm]], chrom, labels, key, arm, j)
            }
        }
        if ("F" %in% names(x) && "F" %in% names(y)) {
            a <- pool_mean(x$H)
            b <- pool_mean(y$H)
            f <- pool_mean(x$F)
            g <- pool_mean(y$F)
            counts[[paste(i, name)]] <- cbind(labels, n = length(a),
                Hup_Fdown_inside = sum(a > 0 & f < 0), Hdown_Fdown_rest = sum(b < 0 & g < 0),
                Hup_down = sum(a > 0 & b < 0),
                Hup_down_Fdown_both = sum(a > 0 & b < 0 & f < 0 & g < 0),
                Hdown_up = sum(a < 0 & b > 0),
                Hdown_up_Fdown_both = sum(a < 0 & b > 0 & f < 0 & g < 0))
        }
    }
}
geography <- rbindlist(results, use.names = TRUE, fill = TRUE)
print(geography[test == "all" & subset == "defined" & metric %in% c("H", "F", "H_amount", "H_composition")])
write_precise(geography, file.path(out, "geography.tsv"))
fwrite(rbindlist(counts), file.path(out, "same_gene_share.tsv"), sep = "\t")
fwrite(rbindlist(membership), file.path(out, "review_gene_membership.tsv.gz"), sep = "\t")

# 38l.6  Do the directions recur in both batches or all four pairs? ---------
# For this sign screen only, the review treated differences smaller than
# 1e-10 points as ties. The marginal product is a descriptive expectation.
splits <- list(all = list(1:4), batch1 = list(c(1, 3)), batch2 = list(c(2, 4)),
               both_batches = list(c(1, 3), c(2, 4)), all_four = as.list(1:4))
events <- list()
for (test_name in c("all", "body", "outside_ATAC", "versus_below", "ATAC")) {
    arms <- same_genes(direct[test == test_name])
    a <- arms$inside
    b <- arms$rest
    x <- chemical_changes(paired_fields(a))
    y <- chemical_changes(paired_fields(b))
    masks <- list(all = rep(TRUE, nrow(a)), min100 = a$min_typed >= 100 & b$min_typed >= 100,
                  sites25 = a$sites >= 25 & b$sites >= 25)
    for (name in names(masks)) for (split in names(splits)) {
        use <- masks[[name]]
        if (!any(use)) next
        passes <- function(values, direction) {
            tests <- lapply(splits[[split]], function(j) direction * pool_mean(values[use, j, drop = FALSE]) > sign_floor)
            Reduce("&", tests)
        }
        for (order in c("up_down", "down_up")) {
            sign <- if (order == "up_down") 1 else -1
            inside <- passes(x$H, sign)
            rest <- passes(y$H, -sign)
            both_m <- passes(x$M, 1) & passes(y$M, 1)
            defined <- complete_values(x$F)[use] & complete_values(y$F)[use]
            lower_share <- defined & passes(x$F, -1) & passes(y$F, -1)
            events[[paste(test_name, name, split, order)]] <- data.table(test = test_name, subset = name,
                assess = split, order = order, n = sum(use), inside = sum(inside), rest = sum(rest),
                joint = sum(inside & rest), product_marginal = mean(inside) * mean(rest) * sum(use),
                both_M_up = sum(inside & rest & both_m), F_ok = sum(defined), F_down_both = sum(inside & rest & lower_share))
        }
    }
}
recurrence <- rbindlist(events)
print(recurrence[test == "all" & subset == "all"])
write_precise(recurrence, file.path(out, "recurrence.tsv"))
cat("Saved all paired review summaries in", out, "\n")
