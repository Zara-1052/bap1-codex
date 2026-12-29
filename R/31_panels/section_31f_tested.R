# 31_panels/section_31f_tested.R
# How much does it matter which peaks and genes define the comparison group?
# Unit  one tested adult peak, gene body, TAD or unique loop anchor
# Inputs  complete adult tests in 31a, tested genes and TADs from 31b, 30i historical loops
#         and staged target definitions in 31e
# Outputs  tables/criteria.tsv, tested_effects.tsv, domain_effects.tsv and adult_units.rds
# Working directory  research/R. Rscript 31_panels/section_31f_tested.R

source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
folder <- "31_panels/tables"
all_tests <- readRDS(file.path(folder, "adult_tests.rds"))
regions <- readRDS(file.path(folder, "panel_regions.rds"))
old <- readRDS("31_panels/historical/sets.rds")
weights <- readRDS(file.path(folder, "chromosome_weights.rds"))
mask <- regions$mask
loops <- fread("30_loops/tables/membership.tsv.gz")[rule == "historical"]
prior_targets <- c(old$loop_targets, old$domains, old$tads[c("TAD_up", "TAD_down")])
assays <- c("ATAC", "K27ac", "K27me3", "K119ub", "DEG")

# 31f.1  Retain every tested peak and split by differential label ------------
# Use one record for every tested region. Include opposite changes and
# below-cutoff regions in the comparison group. Preserve short and long peaks.
ac <- all_tests$K27ac
capped <- unmasked(peak_regions(ac, "cap"), mask)
flag <- hits(capped, old$loop_targets$loops_up)
example <- panel_effect(capped, capped$up, flag, weights)
print(example)
print(capped[up & flag][1])

# 31f.2  First change only the peak definition, keeping the earlier targets ---
# Archive cap intentionally skips the original left base, cap restores it
# and full keeps the full peak span. Gene bodies use their own supplied BEDs.
effects <- eligible <- units <- list()
for (assay in assays) {
    shapes <- if (assay == "DEG") "gene_body" else c("archive_cap", "cap", "full")
    for (shape in shapes) {
        d <- if (shape == "gene_body") regions$genes$adult else
            unmasked(peak_regions(all_tests[[assay]], shape), mask)
        stopifnot(!anyDuplicated(d, by = bed_key))
        if (shape %in% c("cap", "gene_body")) units[[assay]] <- d[, .(chrom, start, end, up, down)]
        indicators <- lapply(prior_targets, function(target) hits(d, target))
        for (side in c("up", "down")) {
            query <- paste0(assay, "_", side)
            staged <- old$queries[[assay]][[query]]
            selected <- d[[side]]
            # Compare both BED conventions on the previous raw key.
            position <- d[selected, ..bed_key]
            if (!shape %in% c("archive_cap", "gene_body")) position[, start := start + 1L]
            eligible[[paste(query, shape)]] <- data.table(query, unit = shape,
                universe = nrow(d), selected = sum(selected), staged = nrow(staged),
                same_interval = sum(same_interval(position, staged)))
            for (target in names(indicators)) {
                z <- panel_effect(d, selected, indicators[[target]], weights)
                counts <- with(z, matrix(c(hits, n - hits, comparison_hits,
                                           comparison_n - comparison_hits), 2L, byrow = TRUE))
                # The Fisher diagnostic is a conditional label test.
                # It does not resample biological replicates.
                z[, label_p := fisher.test(counts)$p.value]
                panel <- if (startsWith(target, "loops_")) "2E" else "1C"
                effects[[paste(query, shape, target)]] <- cbind(data.table(panel, query, target, unit = shape), z)
            }
        }
    }
    cat(assay, "tested intervals complete\n")
}
tested <- rbindlist(effects)
tested[, label_q := p.adjust(label_p, "BH"), by = unit]
setnames(tested, c("comparison_hits", "comparison_n", "lo", "hi", "matched_lo", "matched_hi"),
                  c("others", "n_other", "low", "high", "matched_low", "matched_high"))
# Some conditional tail probabilities are smaller than the smallest
# normal double. Format them with 17 digits before writing the text table.
write_precise(tested, file.path(folder, "tested_effects.tsv"))
fwrite(rbindlist(eligible), file.path(folder, "criteria.tsv"), sep = "\t")

# 31f.3  Next keep each assay fixed while changing the order of masking -------
# For loops use one unmerged coordinate with a flag per class. A TAD is
# retained as a whole. Compare both with the same compartment targets.
units$loops <- unique_arms(loops, mask)
units$TAD <- regions$tads
domains <- list()
for (assay in names(units)) {
    d <- units[[assay]]
    unit <- switch(assay, DEG = "gene_body", loops = "unique_anchor", TAD = "TAD", "cap")
    panel <- if (assay == "loops") "2E" else "1C"
    for (target in names(old$domains)) {
        indicators <- list(prior_target = hits(d, old$domains[[target]]),
                           bin_mask = hits(d, regions$targets$adult$by_bin[[target]]))
        sides <- if (assay == "loops") c("up", "down", "invariant") else c("up", "down")
        for (side in sides) for (method in names(indicators)) {
            query <- paste0(assay, "_", side)
            effect <- panel_effect(d, d[[side]], indicators[[method]], weights, match_width = FALSE)
            domains[[paste(method, query, target)]] <- cbind(data.table(panel, method, query, target, unit), effect)
        }
    }
}
domain_effects <- rbindlist(domains)
setnames(domain_effects, c("comparison_hits", "comparison_n", "lo", "hi"),
                         c("others", "n_other", "low", "high"))
print(domain_effects[query == "K119ub_up"])
fwrite(domain_effects, file.path(folder, "domain_effects.tsv"), sep = "\t")
saveRDS(units, file.path(folder, "adult_units.rds"))
cat("Saved tested adult regions and all population and target comparisons in", folder, "\n")
