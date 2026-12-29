# 38_gene_contacts/section_38o1_partner_ranks.R
# When the other gene contacts the focal bin more, which DNA change agrees?
# Unit  one opportunity, with total weight one per focal gene in a subset
# Inputs  38n control contact maps, 38c grid and matched peak chemistry
# Outputs  tables/estimates.tsv.gz, preference.tsv, omits.tsv.gz, partner_sets/
# Working directory  research/R. Rscript 38_gene_contacts/section_38o1_partner_ranks.R

source("38_gene_contacts/contact_data.R")
source("38_gene_contacts/contact_statistics.R")
out <- gene_table_dir
folder <- file.path(out, "partner_sets")
dir.create(folder, showWarnings = FALSE)
panels <- c("grid", "peak")
assays <- c("ice_area", "raw_area", "ice_one", "raw_one")
ratios <- c(1, 1.5, 2)
alternative_tests <- c("all", "same_1", "other_1", "same_1.5", "other_1.5", "other_repeat")

# 38o.1  Inspect the broad grid before making any contact selection ----------
# In each triplet compare the batch-1 focal change with both batch-2
# changes. Then switch batches. The primary statistic is the mean of the
# two weighted rank differences. A positive sign favors the same gene.
grid <- contact_population("grid")
t <- grid$triplets
contacts <- contact_preference(t, "ice_area")
more_cross_gene <- contacts$P13$vote < 0
gene <- t$focal[more_cross_gene]
weights <- focal_weights(gene)
x <- grid$values$F[more_cross_gene, , ]
example <- data.table(focal = gene, partner = t$partner[more_cross_gene], weight = weights,
    focal1 = x[, 1, 1], same2 = x[, 2, 2], other2 = x[, 3, 2])
print(head(example))
print(example[, .(weight = sum(weight), opportunities = .N), by = focal][1:5])
ranked <- cross_batches(x, t$cc[more_cross_gene], weights)
print(ranked$mean[1, c("rho_same", "rho_other", "rho_gap", "closer", "error_same", "error_other")])

# 38o.2  Define the masks before calculating any association ----------------
# Omit one Hi-C library at a time when asking how often it agrees with
# the choice made in the others. The repeated-age subsets reuse both maps.
selection_rules <- function(t, name, pref, assay) {
    valid <- list(all = rep(TRUE, nrow(t)))
    append_rule <- function(age, label, mask) {
        key <- paste(age, label, sep = "/")
        valid[[key]] <<- mask
    }
    for (age in contact_ages) {
        p <- pref[[age]]
        for (side in c("same", "other")) {
            sign <- if (side == "same") 1 else -1
            for (ratio in ratios) {
                cutoff <- (ratio - 1) / (ratio + 1)
                append_rule(age, paste(side, ratio, sep = "_"), sign * p$vote > cutoff)
            }
            append_rule(age, paste0(side, "_3of3"), rowSums(sign * p$libraries > 0) == 3L)
            append_rule(age, paste0(side, "_repeat"), sign * pref$P13$vote > 0 & sign * pref$adult$vote > 0)
            if (name == "grid") {
                append_rule(age, paste0(side, "_inside15"), sign * p$vote > 0 & t$inside15)
                append_rule(age, paste0(side, "_long"), sign * p$vote > 0 & t$distance >= 100)
            }
            for (j in 1:3) {
                kept <- setdiff(1:3, j)
                samples <- paste0(age, "_ctrl_M", kept)
                first <- as.matrix(t[, paste(samples, assay, "same", sep = "_"), with = FALSE])
                second <- as.matrix(t[, paste(samples, assay, "other", sep = "_"), with = FALSE])
                vote <- contact_vote(rowMeans(first), rowMeans(second))
                append_rule(age, paste0(side, "_omit", j), sign * vote > 0)
            }
        }
        if (name == "grid") append_rule(age, "inside15", t$inside15)
    }
    names(valid)[1] <- "all/all"
    valid
}

# 38o.3  Summarize contact strength separately from the DNA endpoints --------
# Give a contact tie half a vote. A fold-change here is a ratio of weighted
# mean observed/expected signals, without a floor on either signal.
contact_summary <- function(t, use, pref, w, age, condition) {
    result <- data.table(distance_kb = weighted.mean(t$distance[use], w))
    for (stage in contact_ages) {
        v <- pref[[stage]]
        same <- weighted.mean(v$same[use], w)
        other <- weighted.mean(v$other[use], w)
        fraction <- weighted.mean(.5 + .5 * sign(v$vote[use]), w)
        columns <- paste0(stage, c("_same", "_gene_oe", "_other_oe", "_ratio"))
        result[, (columns) := list(fraction, same, other, same / other)]
    }
    result[, held_same := NA_real_]
    if (grepl("_omit", condition)) {
        j <- as.integer(sub(".*_omit", "", condition))
        held <- pref[[age]]$libraries[use, j]
        result[, held_same := weighted.mean(.5 + .5 * sign(held), w)]
    }
    result
}

# Effects and intervals are recomputed on every represented chromosome
# deletion. These first intervals keep the weighted ranks fixed. Section
# 38o2 recalculates the ranks for the prespecified main comparisons.
interval_fields <- function(x) {
    values <- apply(x, 2, genomic_interval)
    z <- as.vector(values)
    columns <- as.vector(outer(c("", "_lo", "_hi"), colnames(values), function(suffix, term) paste0(term, suffix)))
    as.data.table(setNames(as.list(z), columns))
}
run_assay <- function(data, panel, assay) {
    t <- data$triplets
    pref <- contact_preference(t, assay)
    rules <- selection_rules(t, panel, pref, assay)
    contacts <- estimates <- omissions <- assignments <- list()
    for (key in names(rules)) {
        spec <- strsplit(key, "/", fixed = TRUE)[[1]]
        age <- spec[1]
        condition <- spec[2]
        if (assay != "ice_area" && !(condition %in% alternative_tests)) next
        use <- rules[[key]]
        genes <- t$focal[use]
        chromosome <- t$cc[use]
        w <- focal_weights(genes)
        labels <- data.table(population = panel, assay = assay, selection = age, condition = condition)
        n <- data.table(rows = sum(use), genes = uniqueN(genes), chromosomes = uniqueN(chromosome))
        n[, supported := genes >= 40L & chromosomes >= 10L]
        assignments[[key]] <- which(use)
        contacts[[key]] <- cbind(labels, n)
        if (!n$supported) next
        contacts[[key]] <- cbind(contacts[[key]], contact_summary(t, use, pref, w, age, condition))
        marks <- if (grepl("omit", condition) || assay != "ice_area") c("F", "T") else c("F", "T", "H", "M")
        for (mark in marks) {
            z <- data$values[[mark]][use, , , drop = FALSE]
            result <- cross_batches(z, chromosome, w, unique_peaks = panel == "peak")
            for (split in names(result)) {
                info <- cbind(labels, target = mark, split = split,
                              n[, .(triples = rows, genes, chromosomes)])
                estimates[[paste(key, mark, split)]] <- cbind(info, interval_fields(result[[split]]))
            }
            if (assay == "ice_area" && n$chromosomes == 19L) {
                omissions[[paste(key, mark)]] <- cbind(labels, target = mark,
                    data.table(omit = c("none", autosomes)), as.data.table(result$mean))
            }
        }
    }
    list(contacts = rbindlist(contacts, fill = TRUE), estimates = rbindlist(estimates),
         omissions = rbindlist(omissions), indices = assignments)
}

# 38o.4  Use the full grid and the smaller gain-peak panel separately --------
# A peak with an undefined typed denominator in any adult pool is excluded
# from all chemistry contrasts. Report those IDs alongside the populations.
summaries <- list()
for (panel in panels) {
    data <- if (panel == "grid") grid else contact_population("peak")
    fwrite(data$excluded, file.path(folder, paste0(panel, "_undefined.tsv")), sep = "\t")
    for (assay in assays) {
        key <- paste(panel, assay, sep = "_")
        summary <- run_assay(data, panel, assay)
        saveRDS(summary, file.path(folder, paste0(key, ".rds")))
        summaries[[key]] <- summary
        cat(key, nrow(summary$estimates), "effect rows and", sum(!summary$contacts$supported), "unsupported sets\n")
    }
}
estimates <- rbindlist(lapply(summaries, "[[", "estimates"))
preference <- rbindlist(lapply(summaries, "[[", "contacts"), fill = TRUE)
omissions <- rbindlist(lapply(summaries, "[[", "omissions"), fill = TRUE)
stopifnot(!anyDuplicated(estimates, by = c("population", "assay", "selection", "condition", "target", "split")))
print(estimates[population == "grid" & assay == "ice_area" & selection == "P13" & split == "mean" &
    condition %in% c("other_1", "other_1.5", "other_2") & target %in% c("T", "F"),
    .(condition, target, triples, genes, rho_same, rho_other, rho_gap, rho_gap_lo, rho_gap_hi)])
write_precise(estimates, file.path(out, "estimates.tsv.gz"))
write_precise(preference, file.path(out, "preference.tsv"))
write_precise(omissions, file.path(out, "omits.tsv.gz"))
cat("Saved partner choices, all batch contrasts and chromosome deletions in", out, "\n")
