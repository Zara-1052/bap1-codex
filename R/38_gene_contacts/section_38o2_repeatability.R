# 38_gene_contacts/section_38o2_repeatability.R
# Is the same-gene advantage different for 5hmCG share and total modified CG?
# Unit  an equidistant triplet or measured peak, weighted by focal gene
# Inputs  38c and 38n contact and DNA tables, weighted statistics in 38o1
# Outputs  tables/{repeat,ranks,contrast}_{grid,peak}.tsv and repeat_choices/
# Working directory  research/R. Rscript 38_gene_contacts/section_38o2_repeatability.R

source("38_gene_contacts/contact_data.R")
source("38_gene_contacts/contact_statistics.R")
out <- gene_table_dir
folder <- file.path(out, "repeat_choices")
dir.create(folder, showWarnings = FALSE)
rank_checks <- c("all", "same", "other", "P13_other15", "both_other", "both_other15")
comparisons <- list(c("same", "other"), c("P13_same15", "P13_other15"), c("both_same", "both_other"))

# 38o.5  Re-rank the positions after each chromosome is removed ---------------
# Repeated positions produce tied values. Group equal values once, then
# recompute their total mass using the surviving genes at each omission.
exact_gap <- function(z, chromosome, weights) {
    values <- list(z[, 1, 1], z[, 1, 2], z[, 2, 1], z[, 2, 2], z[, 3, 1], z[, 3, 2])
    classes <- lapply(values, function(v) match(v, sort(unique(v))))
    ids <- c(0L, sort(unique(chromosome)))
    vapply(ids, function(omitted) {
        w <- weights * (chromosome != omitted)
        w <- w / sum(w)
        standardized <- lapply(classes, function(groups) {
            mass <- as.vector(rowsum(w, groups))
            r <- (cumsum(mass) - .5 * mass)[groups]
            r <- r - sum(w * r)
            r / sqrt(sum(w * r^2))
        })
        one <- standardized[[1]] * (standardized[[4]] - standardized[[6]])
        two <- standardized[[2]] * (standardized[[3]] - standardized[[5]])
        .5 * sum(w * (one + two))
    }, numeric(1))
}

# 38o.6  Compare H and T on identical rows, then compare selection rules -----
# Require at least 40 focal genes and ten represented chromosomes. The
# repeatability adjustment in contact_statistics.R is omitted if its
# between-batch covariance matrix is not positive definite at every step.
for (tag in c("grid", "peak")) {
    data <- contact_population(tag)
    t <- data$triplets
    y <- data$values
    pref <- contact_preference(t)
    choices <- contact_masks(pref)
    statistics <- checked <- compare <- omitted <- list()
    for (name in names(choices)) {
        use <- choices[[name]]
        results <- comparison_metrics(t, y, use)
        if (is.null(results)) {
            cat("Insufficient genes or chromosomes for", tag, name, "\n")
            next
        }
        statistics[[name]] <- comparison_rows(t, results, use, tag, name)
        if (name %in% rank_checks) {
            cc <- t$cc[use]
            w <- focal_weights(t$focal[use])
            exact <- list()
            for (key in c("F", "T")) {
                exact[[key]] <- exact_gap(y[[key]][use, , ], cc, w)
                stopifnot(abs(exact[[key]][1] - results[[key]][1, "rho_gap"]) <= 1e-10)
            }
            exact[["F-T"]] <- exact$F - exact$T
            omitted[[name]] <- cbind(omitted = c(0, sort(unique(cc))), do.call(cbind, exact))
            for (key in names(exact)) {
                actual <- genomic_interval(exact[[key]])
                fixed <- genomic_interval(results[[key]][, "rho_gap"])
                checked[[paste(name, key)]] <- data.table(population = tag, group = name, target = key,
                    exact = actual[1], exact_lo = actual[2], exact_hi = actual[3],
                    fixed = fixed[1], fixed_lo = fixed[2], fixed_hi = fixed[3])
            }
        }
        if (uniqueN(t$cc[use]) == 19L) compare[[name]] <- results
        cat(tag, name, sum(use), "comparisons and", uniqueN(t$focal[use]), "genes\n")
    }
    # The difference of two selected groups is evaluated using the same
    # omitted chromosome on both sides, so their dependence is retained.
    tests <- list()
    for (pair in comparisons) {
        if (!all(pair %in% names(compare))) next
        a <- compare[[pair[1]]]
        b <- compare[[pair[2]]]
        for (mark in names(y)) for (stat in c("rho_gap", "scaled", "closer")) {
            limits <- genomic_interval(a[[mark]][, stat] - b[[mark]][, stat])
            tests[[paste(pair[1], pair[2], mark, stat)]] <- data.table(population = tag, high = pair[1],
                low = pair[2], target = mark, stat = stat, diff = limits[1], lo = limits[2], hi = limits[3])
        }
    }
    record <- list(masks = choices, chromosomes = t$cc, focal = t$focal, rows = t$original_row,
                   statistics = compare, exact = omitted)
    saveRDS(record, file.path(folder, paste0(tag, ".rds")))
    write_precise(rbindlist(statistics), file.path(out, paste0("repeat_", tag, ".tsv")))
    write_precise(rbindlist(checked), file.path(out, paste0("ranks_", tag, ".tsv")))
    write_precise(rbindlist(tests), file.path(out, paste0("contrast_", tag, ".tsv")))
    print(rbindlist(checked))
}
cat("Saved fixed-rank and reranked comparisons for grid and peak populations in", out, "\n")
