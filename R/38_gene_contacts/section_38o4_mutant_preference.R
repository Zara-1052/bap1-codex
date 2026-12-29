# 38_gene_contacts/section_38o4_mutant_preference.R
# Is a strong control preference for another gene still present in mutants?
# Unit  one 5 kb opportunity on common map support, weighted by focal gene
# Inputs  38c, 38n2 and 38n3 DNA and contact measurements
# Outputs  tables/mutant_{directions,response}.tsv and mutant_sets.rds
# Working directory  research/R. Rscript 38_gene_contacts/section_38o4_mutant_preference.R
#
# This restriction followed a late review. Requiring concordance across
# groups selects positions. It does not establish a constant contact rate.

source("38_gene_contacts/contact_data.R")
source("38_gene_contacts/contact_statistics.R")
out <- gene_table_dir
data <- contact_population("grid")
shared <- readRDS(file.path(out, "shared_grid.rds"))
limits <- c(1, 1.5)
groups <- c("ctrl", "mut")

# 38o.9  Align to the previous response arrays by the original row index ----
# The saved ID starts at zero and identifies a row of the control grid.
i <- shared$id + 1L
t <- data$triplets[i]
keys <- c("chrom", "focal", "partner", "center", "same", "other")
stopifnot(all(vapply(keys, function(k) all(t[[k]] == shared[[k]]), logical(1))))
values <- lapply(data$values, function(y) y[i, , , drop = FALSE])
maps <- list()
for (group in groups) {
    preferences <- contact_preference(shared, genotype = group)
    for (age in contact_ages) maps[[paste(group, age, sep = "_")]] <- preferences[[age]]
}
cat(nrow(t), "common triplets and", uniqueN(t$focal), "focal genes\n")

# 38o.10  Separate direction from meeting the prespecified threshold --------
# Assignment uses three library means per genotype and age. It never
# requires that each individual library chose the same side.
directions <- responses <- sets <- list()
for (cutoff in limits) for (side in c("other", "same")) {
    tag <- paste(side, sprintf("%.1f", cutoff), sep = "_")
    votes <- lapply(maps, function(z) {
        if (side == "other") z$other > cutoff * z$same else z$same > cutoff * z$other
    })
    masks <- c(votes, list(ctrl_both = votes$ctrl_P13 & votes$ctrl_adult,
                           mut_both = votes$mut_P13 & votes$mut_adult,
                           all_four = Reduce("&", votes)))
    for (name in names(masks)) {
        keep <- masks[[name]]
        g <- t$focal[keep]
        weights <- focal_weights(g)
        trial <- paste(tag, name)
        sets[[trial]] <- shared$id[keep]
        for (target in names(maps)) {
            rates <- maps[[target]]
            preferred <- if (side == "other") rates$other[keep] > rates$same[keep] else rates$same[keep] > rates$other[keep]
            directions[[paste(trial, target)]] <- data.table(assignment = name, condition = tag,
                measured = target, triples = length(g), genes = uniqueN(g), same_direction_rows = sum(preferred),
                direction = weighted.mean(preferred, weights), threshold_agree = weighted.mean(votes[[target]][keep], weights))
        }
        estimates <- comparison_metrics(t, values, keep)
        responses[[trial]] <- comparison_rows(t, estimates, keep, tag, name)
        cat(tag, name, length(g), "triplets in", uniqueN(g), "genes\n")
    }
}
summary <- rbindlist(directions)
results <- rbindlist(responses)
setnames(results, "population", "condition")
print(summary[assignment == "ctrl_both" & condition == "other_1.5"])
print(results[group == "all_four" & condition == "other_1.5" & target %in% c("F", "T", "F-T") & stat == "rho_gap"])
write_precise(summary, file.path(out, "mutant_directions.tsv"))
write_precise(results, file.path(out, "mutant_response.tsv"))
saveRDS(sets, file.path(out, "mutant_sets.rds"))
cat("Saved mutant contact comparisons on common support in", out, "\n")
