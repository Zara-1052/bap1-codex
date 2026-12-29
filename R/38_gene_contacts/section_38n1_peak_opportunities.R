# 38_gene_contacts/section_38n1_peak_opportunities.R
# Which reflected CpGs can be compared on the same Hi-C maps?
# Unit  one measured gain peak with at least ten jointly visible CpG pairs
# Inputs  38a/c genic sites and map support, 38m1–2 matched positions
# Outputs  tables/peak_DNA.rds, mirrors.rds, coverage.tsv, mirror_exclusions.tsv.gz
# Working directory  research/R. Rscript 38_gene_contacts/section_38n1_peak_opportunities.R

source("38_gene_contacts/sites.R")
source("38_gene_contacts/site_means.R")
out <- gene_table_dir
sites <- fread(file.path(out, "mirror_pairs.tsv.gz"))
source <- readRDS(file.path(out, "direct_mirror.rds"))
support <- readRDS(file.path(out, "map_support.rds"))
coverage <- fread(file.path(out, "grid_coverage.tsv"))
bin_bp <- 5000L
offset_bins <- c(4L, 100L)
minimum_pairs <- 10L

# 38n.1  Assign all three positions to their 5 kb bins ----------------------
# Peak location is the mean coordinate of its measured CpGs. The two
# exact distances can become unequal after assigning bins. Require both
# arms individually in the 20–500 kb range, with all neighbors observed.
stopifnot(!anyDuplicated(source$peak))
match_peak <- match(sites$peak, source$peak)
stopifnot(!anyNA(match_peak), all(sites$chrom == source$chrom[match_peak]))
positions <- data.table(chrom = sites$chrom, peak = sites$peak, at = source$center[match_peak],
                         pos1 = sites$same, pos2 = sites$neighbor)
positions[, center := as.integer(at %/% bin_bp)]
positions[, same := pos1 %/% bin_bp]
positions[, other := pos2 %/% bin_bp]
positions[, dist1 := abs(center - same)]
positions[, dist2 := abs(center - other)]
positions[, distance_ok := pmin(dist1, dist2) >= offset_bins[1] & pmax(dist1, dist2) <= offset_bins[2]]
for (role in c("center", "same", "other")) {
    key <- data.table(chrom = positions$chrom, start = positions[[role]] * bin_bp)
    ok <- support[key, on = .(chrom, start), safe3]
    stopifnot(!anyNA(ok))
    set(positions, j = paste0(role, "_visible"), value = ok)
}
positions[, visible := center_visible & same_visible & other_visible]
positions[, n_measured := sum(distance_ok & visible), by = peak]
positions[, retained := distance_ok & visible & n_measured >= minimum_pairs]
print(positions[, .(pairs = .N, peaks = uniqueN(peak)), by = .(distance_ok, visible, retained)])
kept <- positions[retained == TRUE]
stopifnot(max(abs(kept$dist1 - kept$dist2)) <= 2L)
fwrite(positions, file.path(out, "mirror_exclusions.tsv.gz"), sep = "\t")

# 38n.2  Recalculate each arm on the newly retained positions ---------------
# The peak's direct count mean remains fixed. Recompute both comparison
# arms using 38a site percentages, matching the original storage boundary.
tags <- paste0("anchor_", fields)
peak_records <- mirrors <- list()
for (ch in autosomes) {
    selected <- kept[chrom == ch]
    all <- read_genic(ch)
    ids <- unique(selected$peak)
    d <- source[match(ids, peak), c("peak", "focal", "other", "center", "n_anchor", tags), with = FALSE]
    setnames(d, "other", "partner")
    by_peak <- selected[, .(n_pairs = .N, kb = mean(abs(pos1 - at)) / 1000), by = peak]
    stopifnot(identical(by_peak$peak, d$peak))
    d <- cbind(d, by_peak[, .(n_pairs, kb)])
    for (side in c("same", "other")) {
        pos <- if (side == "same") selected$pos1 else selected$pos2
        gene <- if (side == "same") d$focal else d$partner
        i <- match(pos, all$pos)
        stopifnot(!anyNA(i), all(all$gene[i] == gene[match(selected$peak, ids)]))
        measured <- site_means(as.matrix(all[i, ..fields]), selected$peak)
        ordered <- measured$means[match(d$peak, measured$ids), , drop = FALSE]
        d[, (paste0(side, "_", fields)) := as.data.table(ordered)]
    }
    d[, chrom := ch]
    peak_records[[ch]] <- d
    mirrors[[ch]] <- selected[, .(peak, pos1, pos2, center, same, other, chrom)]
    coverage[chrom == ch, c("peaks", "mirrors") := .(nrow(d), nrow(selected))]
}
peaks <- rbindlist(peak_records)
mirrors <- rbindlist(mirrors)
print(coverage)
stopifnot(!anyDuplicated(peaks$peak), sum(peaks$n_pairs) == nrow(mirrors))
saveRDS(peaks, file.path(out, "peak_DNA.rds"))
saveRDS(mirrors, file.path(out, "mirrors.rds"))
fwrite(coverage, file.path(out, "coverage.tsv"), sep = "\t")
cat("Saved", nrow(peaks), "peaks and", nrow(mirrors), "visible site pairs in", out, "\n")
