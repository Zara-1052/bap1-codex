# 36_architecture/section_36h4b_exact_pc1.R
# Which local PC1 classifications change at exactly zero or 0.1?
# Unit  one selected 25 kb bin, then one dyad and one matched-region effect
# Inputs  33a integer PC1 totals, 36h4 masks and region means, 01b sites, 36h1 matches
# Outputs  36_architecture/tables/{pc1_boundary_rows.tsv,pc1_mask_changes.tsv,
#          pc1_site_changes.tsv,within_exact.tsv,within_exact_support.tsv.gz,
#          sites_exact.tsv.gz,site_masks_exact.rds}
# Working directory  research/R. Rscript 36_architecture/section_36h4b_exact_pc1.R

suppressPackageStartupMessages(library(data.table))
source("shared/measurements.R")
source("36_architecture/contrast_statistics.R")
source("36_architecture/matching.R")
source("36_architecture/within_pair_effects.R")
setDTthreads(1L)
out <- "36_architecture/tables"
historical <- fread(file.path(out, "within_regions.tsv"))
original_sites <- readRDS(file.path(out, "sites.rds"))
masks <- readRDS(file.path(out, "site_masks.rds"))
panel <- readRDS(file.path(out, "region_masks.rds"))$panel
pairs <- readRDS(file.path(out, "window_matches.rds"))$matches$mid$pairs
pools <- readRDS(file.path(out, "omics.rds"))$metadata[mark == "hmc", sample_id]
ticks <- fread("33_compartments/tables/exact_signs.tsv.gz")
fields <- as.vector(rbind(paste0(pools, "_mc"), paste0(pools, "_hmc")))
local_masks <- c("follow","small","follow_small")

# 36h4b.1  Evaluate strict thresholds on the original measurement grid ----
# A single-library PC1 is in thousandths. Three-library means therefore
# have denominator 3,000. An absolute change of exactly 300 ticks must fail
# the strict <0.1 requirement. A zero age trend has no direction.
controls <- ticks[panel[, .(chrom, start, end, idx, direction, follow, small)], on = .(chrom, start, end)]
stopifnot(nrow(controls) == nrow(panel), !anyNA(controls))
controls[, small_exact := abs(early_mut - early) < 300L & abs(adult_mut - adult) < 300L]
controls[, follow_exact := (adult - early) * direction > 0L & (adult_mut - early_mut) * direction > 0L]
controls[, equality := abs(early_mut - early) == 300L | abs(adult_mut - adult) == 300L |
                        adult == early | adult_mut == early_mut]
changed <- controls[small != small_exact | follow != follow_exact]
stopifnot(all(changed$equality))
print(changed[, .N, by = .(small, small_exact, follow, follow_exact)])
write_precise(controls[equality == TRUE], file.path(out, "pc1_boundary_rows.tsv"))

# 36h4b.2  Carry the revised classifications back to individual dyads -----
# Keep the genomic mask, the common-site requirement and the selection of
# region pairs as in 36h4. Recompute only the three local PC1 subsets.
site_changes <- details <- list()
for (ch in names(masks)) {
    sites <- read_sites(ch)
    rows <- masks[[ch]]$row
    idx <- masks[[ch]]$idx
    sub <- controls[chrom == ch]
    enclosing <- match(sites$pos[rows] %/% 25000L, sub$start %/% 25000L)
    stopifnot(!anyNA(enclosing))
    follow <- sub$follow_exact[enclosing]
    small <- sub$small_exact[enclosing]
    corrected <- list(follow = follow, small = small, follow_small = follow & small)
    rates <- cbind(sites$milli[rows, , "mc"], sites$milli[rows, , "hmc"]) / 10
    colnames(rates) <- c(paste0(pools, "_mc"), paste0(pools, "_hmc"))
    rates <- rates[, fields]
    for (label in local_masks) {
        keep <- corrected[[label]]
        prior <- masks[[ch]]$masks[[label]]
        masks[[ch]]$masks[[label]] <- keep
        site_changes[[length(site_changes) + 1L]] <- data.table(chrom = ch, mask = label,
              historical = sum(prior), corrected = sum(keep), removed = sum(prior & !keep), added = sum(keep & !prior))
        current <- sort(unique(idx[keep]))
        group <- match(idx[keep], current)
        counts <- tabulate(group, length(current))
        means <- rowsum(rates[keep, ], group) / counts
        details[[length(details) + 1L]] <- cbind(as.data.table(means), idx = current, sites = counts, mask = label)
    }
}
support <- rbindlist(site_changes)
print(support[, .(removed = sum(removed), added = sum(added)), by = mask])
detail <- rbind(original_sites[!mask %in% local_masks], rbindlist(details))
estimates <- within_pair_effects(detail, pairs, pools, 100L)
write_precise(detail, file.path(out, "sites_exact.tsv.gz"))
write_precise(support, file.path(out, "pc1_site_changes.tsv"))
saveRDS(masks, file.path(out, "site_masks_exact.rds"))
write_precise(estimates$support, file.path(out, "within_exact_support.tsv.gz"))
write_precise(estimates$results, file.path(out, "within_exact.tsv"))

# 36h4b.3  Compare eligibility, sign and uncertainty for every endpoint ----
# The two interval decisions can differ. Compare each to zero separately.
keys <- c("mask","measure","contrast")
changes <- merge(historical, estimates$results, by = keys, suffixes = c("_original","_exact"))
changes[, `:=`(delta = estimate_exact - estimate_original,
               sign_changed = sign(estimate_original) != sign(estimate_exact),
               changed_library = (lo_original > 0 | hi_original < 0) != (lo_exact > 0 | hi_exact < 0),
               changed_chr = (chr_lo_original > 0 | chr_hi_original < 0) != (chr_lo_exact > 0 | chr_hi_exact < 0))]
print(changes[mask %in% local_masks & measure == "hmc" & contrast == "interaction",
              .(mask, pairs_original, pairs_exact, estimate_original, estimate_exact, delta)])
print(changes[, .(sign = sum(sign_changed), library = sum(changed_library), spatial = sum(changed_chr))])
write_precise(changes, file.path(out, "pc1_mask_changes.tsv"))
cat("Saved exact PC1 thresholds and paired-window sensitivity in", out, "\n")
