# 32_promoters/section_32o3_abc_thresholds.R
# Which ABC classifications move, and which positive contacts might be replacements?
# Unit  a selected ABC link and its gene-level history of promoter imputation
# Inputs  32o1 recreated field replacements, Step 6 links and retained self-promoter tables
# Outputs  32_promoters/tables/abc/abc_{threshold_transition.tsv,threshold_rounding.tsv,
#          possible_imputations.tsv.gz,restored_all.tsv.gz}
# Working directory  research/R. Rscript 32_promoters/section_32o3_abc_thresholds.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("32_promoters/abc_pairs.R")
setDTthreads(1L)
out <- "32_promoters/tables/abc"
abc <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/abc")
file <- file.path(abc, "results/delta_abc_all_pairs.tsv")
small <- file.path(abc, "results/delta_abc_significant.tsv")
threshold <- .01
source <- as.data.table(tsv_decimal(file))
significant <- as.data.table(tsv_decimal(small))
# Restore from the full-precision RDS in 32o1. Exporting the original
# six decimal places avoids a second parser-dependent last-bit shift.
restorations <- readRDS(file.path(out, "repaired.rds"))[restored_genotype != "neither"]
replacements <- list()
for (genotype in c("WT","KO")) {
    part <- restorations[restored_genotype == genotype]
    fields <- paste0(pair_fields, "_", genotype)
    values <- part[, fields, with = FALSE]
    setnames(values, pair_fields)
    replacements[[genotype]] <- cbind(part[, ..pair_key], values, reinstated_condition = genotype,
                    dABC_fixed = part$dABC, dAC_fixed = part$dAC, lost_threshold = abs(part$dABC) <= .01)
}
restorations <- rbindlist(replacements)
genes <- readRDS("32_promoters/tables/genes.rds")

# 32o3.1  Separate the printed threshold from the original selection -------
# The utility accepts a coordinate-matched subset. Recompute both changes
# at the precision of the two genotype columns, including unchanged pairs.
x <- restore_abc_pairs(source, restorations)
stopifnot(nrow(x) == nrow(source), sum(x$restored_genotype != "neither") == nrow(restorations))
index <- x[restorations, on = pair_key, which = TRUE]
stopifnot(all(abs(x$delta_ABC[index] - restorations$dABC_fixed) < 1e-9),
          all(abs(x$delta_unnorm[index] - restorations$dAC_fixed) < 1e-9),
          all((abs(x$delta_ABC[index]) <= threshold) == restorations$lost_threshold))
printed <- source[abs(delta_ABC) > threshold]
only_release <- significant[!printed, on = pair_key]
only_printed <- printed[!significant, on = pair_key]
discrepancy <- rbindlist(list(left_only = only_release[, ..pair_key], right_only = only_printed[, ..pair_key]), idcol = "_merge")
discrepancy[, delta_ABC := source[discrepancy, on = pair_key, delta_ABC]]
stopifnot(all(abs(discrepancy$delta_ABC) == threshold))
print(discrepancy)
write_precise(discrepancy, file.path(out, "abc_threshold_rounding.tsv"))
printed_utility <- copy(x)
for (field in c(paste0(pair_fields, "_WT"), paste0(pair_fields, "_KO"), "distance", "delta_ABC", "delta_unnorm")) {
    set(printed_utility, j = field, value = sprintf("%.6f", x[[field]]))
}
fwrite(printed_utility, file.path(out, "abc_restored_all.tsv.gz"), sep = "\t", quote = FALSE, na = "NA")

# 32o3.2  Flag a power-law match only when all self-promoters and all
# retained links of that gene agree. Coincidences at printed precision
# can occur, so these are candidate replacements, not confirmed calls.
checks <- list()
for (genotype in c("WT","KO")) {
    path <- file.path(abc, "repo/results", paste0(genotype, "_cerebellum"),
                      "Predictions/EnhancerPredictionsFull_threshold0.02_self_promoter.tsv")
    fields <- c("TargetGene", "isSelfPromoter", "hic_contact", "powerlaw_contact")
    y <- as.data.table(tsv_decimal(path, fields))
    self <- y[isSelfPromoter == TRUE, .(all_promoters = all(hic_contact == powerlaw_contact)), by = TargetGene]
    guesses <- x[TargetGene %in% self[all_promoters == TRUE, TargetGene]]
    predicted <- exp(5.9594510043736655 - 1.024238616787792 * log(pmax(guesses$distance, 5000) + 1))
    guesses[, agrees := abs(get(paste0("hic_contact_", genotype)) - predicted) <= .50001e-6]
    matched <- guesses[, .(all_links = all(agrees)), by = TargetGene]
    confirmed <- matched[all_links == TRUE, TargetGene]
    x[, (paste0("candidate_imputed_", genotype)) := TargetGene %in% confirmed]
    checks[[genotype]] <- data.table(genotype, matching_self = sum(self$all_promoters),
                                      matching_all = length(confirmed), pairs = sum(x$TargetGene %in% confirmed))
}
print(rbindlist(checks))
fwrite(rbindlist(checks), file.path(out, "imputation_counts.tsv"), sep = "\t")

# 32o3.3  Keep all nine before-by-after cells in each population -----------
x[, has_RNA := TargetGene %in% genes[!is.na(adult_lfc), name]]
classify <- function(v) fifelse(v > threshold, "gain", fifelse(v < -threshold, "loss", "other"))
x[, source_class := classify(source$delta_ABC)]
x[, restored_class := classify(delta_ABC)]
x[, candidate_imputed := candidate_imputed_WT | candidate_imputed_KO]
groups <- list(all = x, RNA = x[has_RNA == TRUE], RNA_nonpromoter = x[has_RNA & class != "promoter"])
rows <- list()
for (population in names(groups)) {
    for (gate in c("all", "restored_only")) {
        d <- groups[[population]]
        if (gate == "restored_only") d <- d[restored_genotype != "neither"]
        for (status in c("gain","loss","other")) {
            after <- d[source_class == status, restored_class]
            rows[[paste(population, gate, status)]] <- data.table(population, gate, source_class = status,
                   n = length(after), gain = sum(after == "gain"), loss = sum(after == "loss"), other = sum(after == "other"))
        }
    }
}
summary <- rbindlist(rows)
print(summary)
fwrite(summary, file.path(out, "abc_threshold_transition.tsv"), sep = "\t")
fields <- c(pair_key, "has_RNA", "candidate_imputed_WT", "candidate_imputed_KO")
fwrite(x[candidate_imputed == TRUE, ..fields], file.path(out, "abc_possible_imputations.tsv.gz"), sep = "\t")
cat("Saved strict threshold decisions and both self-contact checks in", out, "\n")
