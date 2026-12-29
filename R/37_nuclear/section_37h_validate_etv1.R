# 37_nuclear/section_37h_validate_etv1.R
# Can the public Etv1 contact maps recover the scores used to map Fig. 5j?
# Unit  one enhancer window in each public map or each matched day
# Inputs  37b assignments, 37d2 public mask and 37e per-bin contact scores
# Outputs  37_nuclear/tables/public_{by_locus,check,directions,pixels}
# Working directory  research/R. Rscript 37_nuclear/section_37h_validate_etv1.R

suppressPackageStartupMessages({ library(data.table); library(Matrix); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/locus_contacts.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
loci <- fread(file.path(out, "enh_loci.tsv.gz"))
grid <- readRDS(file.path(out, "public_unmasked_grid.rds"))
samples <- grid$sources$sample
reference <- c("d8_ctrl5j", "d8_KD", "d14_ctrl5j", "d14_KD")
np <- reticulate::import("numpy", convert = FALSE)
random <- np$random$default_rng(50226L)

# 37h.1  Preserve the measured fraction of each source window --------------
# These four maps use separate finite positive KR masks. Compare scores at
# the same coordinates before examining the perturbation differences.
at_locus <- direct <- association <- list()
for (k in seq_along(samples)) {
    bins <- network_table(out, "public_unmasked", samples[k])
    values <- locus_scores(bins, loci)
    direct[[k]] <- direct_public_count(grid, samples[k], bins, random)
    at_locus[[k]] <- cbind(loci[, .(locus, group)], values, sample = samples[k])
    metrics <- setdiff(names(values), "support")
    for (method in metrics) {
        association[[length(association) + 1L]] <- cbind(
            data.table(comparison = reference[k], score = method),
            score_correlation(loci[[reference[k]]], values[[method]]))
    }
}
print(rbindlist(direct))
print(rbindlist(at_locus)[locus == "enh001", .(locus, sample, support, balanced_oe_enh)])

# 37h.2  Does the day-14 direction agree within all three Etv1 groups? ------
# These are the authors' own perturbation maps. Agreement checks score
# identity and window placement. It cannot validate an independent cohort.
directions <- list()
for (day in c("d8", "d14")) {
    index <- if (day == "d8") 1L else 3L
    for (method in metrics) {
        before <- at_locus[[index]][[method]]
        after <- at_locus[[index + 1L]][[method]]
        keep <- which(before > 0 & after > 0)
        published <- loci[[paste0(day, "_log2KD")]][keep]
        response <- log2(after[keep] / before[keep])
        association[[length(association) + 1L]] <- cbind(
            data.table(comparison = paste0(day, "_log2KD"), score = method),
            score_correlation(published, response))
        for (label in c("strong", "weak", "NC")) {
            group <- loci$group[keep] == label
            directions[[length(directions) + 1L]] <- data.table(
                comparison = day, score = method, group = label, n = sum(group), published = mean(published[group]),
                measured = mean(response[group]), measured_med = median(response[group]),
                measured_neg = sum(response[group] < 0))
        }
    }
}
print(rbindlist(association)[score == "balanced_oe_enh"])
print(rbindlist(directions)[score == "balanced_oe_enh"])
write_precise(rbindlist(at_locus), file.path(out, "public_by_locus.tsv.gz"))
write_precise(rbindlist(direct), file.path(out, "public_pixels.tsv"))
write_precise(rbindlist(association), file.path(out, "public_check.tsv"))
write_precise(rbindlist(directions), file.path(out, "public_directions.tsv"))
cat("Saved raw, uniform and conditional score comparisons in", out, "\n")
