# 38_gene_contacts/section_38o3_technical.R
# Could batch, sex or a numerical tie account for the partner choice?
# Unit  a genomic triplet under a specified library contrast or cutoff
# Inputs  38c and 38n grid and contact measurements
# Outputs  tables/technical.tsv, thresholds.tsv, tie_sensitivity.tsv,
#          threshold_changes.tsv.gz, technical_assignments.rds
# Working directory  research/R. Rscript 38_gene_contacts/section_38o3_technical.R

source("38_gene_contacts/contact_data.R")
source("38_gene_contacts/contact_statistics.R")
out <- gene_table_dir
data <- contact_population("grid")
t <- data$triplets
grid <- readRDS(file.path(out, "grid.rds"))
index <- grid_index(t, grid)
observed <- bin_chemistry(grid)
masks <- contact_masks(contact_preference(t), full = FALSE)
compare <- c("all", "other", "both_other", "P13_other15")
assays <- c("ice_area", "ice_one", "raw_area", "raw_one")

# 38o.7  Define outcomes on disjoint samples at the two ends -----------------
# The two columns can be genotypes compared separately by sex, or sex or
# batch differences within a genotype. These descriptive controls are not
# random relabelings. Adult pool order is F1, F2, M1, M2 in each genotype.
alternative_differences <- function(x) {
    list(control_batch = cbind(x[, 2] - x[, 1], x[, 4] - x[, 3]),
         mutant_batch = cbind(x[, 6] - x[, 5], x[, 8] - x[, 7]),
         control_sex = cbind(x[, 3] - x[, 1], x[, 4] - x[, 2]),
         mutant_sex = cbind(x[, 7] - x[, 5], x[, 8] - x[, 6]),
         GxSex = cbind((x[, 7] - x[, 3]) - (x[, 5] - x[, 1]), (x[, 8] - x[, 4]) - (x[, 6] - x[, 2])),
         female = cbind(x[, 5] - x[, 1], x[, 6] - x[, 2]),
         male = cbind(x[, 7] - x[, 3], x[, 8] - x[, 4]),
         other_sexes = cbind(x[, 5] - x[, 1], x[, 8] - x[, 4]),
         other_sexes2 = cbind(x[, 7] - x[, 3], x[, 6] - x[, 2]))
}
rows <- alternatives <- list()
for (mark in c("T", "F")) {
    alternatives[[mark]] <- alternative_differences(observed[[mark]])
    for (name in names(alternatives[[mark]])) {
        changes <- alternatives[[mark]][[name]]
        values <- array(changes[as.vector(index), ], c(nrow(t), 3, 2))
        for (group in compare) {
            use <- masks[[group]]
            metrics <- comparison_metrics(t, setNames(list(values), mark), use)
            rows[[paste(mark, name, group)]] <- comparison_rows(t, metrics, use, name, group)
        }
        cat(mark, name, "tested on", length(compare), "comparison sets\n")
    }
}
technical <- rbindlist(rows)
print(technical[group == "P13_other15" & stat == "rho_gap"])
write_precise(technical, file.path(out, "technical.tsv"))
saveRDS(list(positions = index, alternatives = alternatives, selection = masks[compare]),
        file.path(out, "technical_assignments.rds"))

# 38o.8  Compare two mathematically equivalent 1.5-fold rules ----------------
# A strict 1.5 ratio corresponds to a normalized difference above 0.2.
# Finite precision near the threshold is most relevant to a single raw
# pixel. Keep the exact row identities for the stricter-cut comparison.
counts <- switches <- sensitivity <- list()
for (assay in assays) {
    preferences <- contact_preference(t, assay)
    for (age in contact_ages) for (side in c("same", "other")) {
        p <- preferences[[age]]
        sign <- if (side == "same") 1 else -1
        value <- sign * p$vote
        primary <- value > .2
        alternative <- if (side == "same") p$same > 1.5 * p$other else p$other > 1.5 * p$same
        margin <- value > .2000001
        changed <- which(primary != alternative | primary != margin)
        name <- paste(assay, age, side)
        counts[[name]] <- data.table(variant = assay, age = age, side = side, primary = sum(primary),
            division = sum(alternative), margin = sum(margin), disagree = sum(primary != alternative),
            ambiguous = sum(primary != margin))
        if (length(changed)) {
            switches[[name]] <- cbind(variant = assay, age = age, side = side,
                t[changed, .(chrom, center, same, other, focal, partner)],
                data.table(value = value[changed], primary = primary[changed],
                           division = alternative[changed], margin = margin[changed]))
        }
        if (assay != "raw_one") next
        for (cut in c(.2, .2000001)) {
            use <- value > cut
            cc <- t$cc[use]
            w <- focal_weights(t$focal[use])
            for (mark in c("T", "F")) {
                result <- cross_batches(data$values[[mark]][use, , ], cc, w)$mean
                ci <- genomic_interval(result[, "rho_gap"])
                sensitivity[[paste(name, cut, mark)]] <- data.table(age, group = side, threshold = cut,
                    endpoint = mark, n = sum(use), estimate = ci[1], lo = ci[2], hi = ci[3])
            }
        }
    }
}
print(rbindlist(counts))
fwrite(rbindlist(counts), file.path(out, "thresholds.tsv"), sep = "\t")
write_precise(rbindlist(switches), file.path(out, "threshold_changes.tsv.gz"))
tie_sensitivity <- rbindlist(sensitivity)
setnames(tie_sensitivity, "endpoint", "key")
write_precise(tie_sensitivity, file.path(out, "tie_sensitivity.tsv"))
cat("Saved all technical and threshold checks in", out, "\n")
