# 38_gene_contacts/section_38p5_expression.R
# Are partner changes selected simply by differences in normal expression?
# Unit  one bin triplet, restricted by independent expression in both genes
# Inputs  38c bin means, 38d2 expression and 38n2 matched contact frequencies
# Outputs  tables/expression_{groups.tsv,amplitude.tsv,subsets.rds}
# Working directory  research/R. Rscript 38_gene_contacts/section_38p5_expression.R

source("38_gene_contacts/partner_models.R")
out <- gene_table_dir
grid <- readRDS(file.path(out, "grid.rds"))
external <- readRDS(file.path(out, "external.rds"))
data <- contact_population("grid")
t <- data$triplets
index <- grid_index(t, grid)
maximum_near <- 1
minimum_apart <- 2
sources <- c("adult_gc", "adult_other")
stopifnot(identical(grid[, ..scale_keys], external[, ..scale_keys]))

# 38p.13  Keep the same reference availability in all three positions -------
# The expression unit is log2(mean CPM + 0.5). The focal and same-gene
# positions must have identical expression. The other arm can be higher.
fields <- c(reference_granule, reference_other)
measured <- complete.cases(external[, ..fields])
ok <- rowSums(matrix(measured[index], ncol = 3L)) == 3L
pref <- contact_masks(contact_preference(t), full = FALSE)
observations <- bin_chemistry(grid)
observations <- lapply(observations, function(y) y[, 5:8] - y[, 1:4])
groups <- effects <- memberships <- list()

# 38p.14  Orient partner changes by which gene has higher expression --------
# Use the gene weights appropriate to each subgroup. Keep the strength of
# the focal response as a separate quantity. Requiring different expression
# is a selection on the reference, independent of the mutant outcomes.
amplitudes <- function(keep, orientation, labels) {
    g <- t$focal[keep]
    chrom <- t$cc[keep]
    if (uniqueN(g) < 40L || uniqueN(chrom) < 10L) return(NULL)
    weight <- focal_weights(g)
    rows <- list()
    for (mark in names(observations)) {
        change <- observations[[mark]]
        focal <- change[index[keep, 1], ]
        same <- change[index[keep, 2], ]
        other <- change[index[keep, 3], ]
        high <- same
        low <- other
        switch <- orientation[keep] < 0
        high[switch, ] <- other[switch, ]
        low[switch, ] <- same[switch, ]
        values <- list(focal = focal, same = same, other = other, high = high, low = low, high_low = high - low)
        for (which in names(values)) {
            moments <- chromosome_sums(cbind(1, values[[which]]) * weight, chrom)
            means <- moments[, -1] / moments[, 1]
            limits <- genomic_interval(rowMeans(means))
            result <- data.table(outcome = mark, which = which, rows = length(g), genes = uniqueN(g),
                mean = limits[1], lo = limits[2], hi = limits[3], F1 = means[1, 1], F2 = means[1, 2],
                M1 = means[1, 3], M2 = means[1, 4])
            rows[[paste(mark, which)]] <- cbind(labels, result)
        }
    }
    rbindlist(rows)
}

# 38p.15  Contrast nearby and separated levels, then exchange direction -----
# Bins in the gap between one and two expression units enter neither
# subset. For separated genes, test the strong and weak focal sides too.
for (source in sources) {
    x <- matrix(external[[source]][index], ncol = 3L)
    stopifnot(all(x[ok, 1] == x[ok, 2]))
    difference <- x[, 1] - x[, 3]
    selection <- list(near = abs(difference) <= maximum_near, apart = abs(difference) >= minimum_apart)
    for (scope in names(selection)) for (group in reference_sets) {
        use <- ok & selection[[scope]] & pref[[group]]
        name <- paste(source, scope, sep = "_")
        key <- paste(name, group)
        model <- comparison_metrics(t, data$values[c("T", "F")], use)
        groups[[key]] <- comparison_rows(t, model, use, name, group)
        memberships[[key]] <- which(use)
        if (scope != "apart") next
        subsets <- list(all = use, strong_center = use & difference > 0, weak_center = use & difference < 0)
        for (direction in names(subsets)) {
            labels <- data.table(source = source, group = group, direction = direction)
            effects[[paste(key, direction)]] <- amplitudes(subsets[[direction]], sign(difference), labels)
        }
    }
    cat("Compared", source, "on", sum(ok), "triplets with complete reference expression\n")
}
results <- rbindlist(groups)
setnames(results, "population", "selection")
amplitude <- rbindlist(effects)
print(amplitude[direction == "all" & which == "high_low" & outcome %in% c("F", "T")])
write_precise(results, file.path(out, "expression_groups.tsv"))
write_precise(amplitude, file.path(out, "expression_amplitude.tsv"))
saveRDS(memberships, file.path(out, "expression_subsets.rds"))
cat("Saved all comparisons oriented by external expression in", out, "\n")
