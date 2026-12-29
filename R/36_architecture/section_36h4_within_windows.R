# 36_architecture/section_36h4_within_windows.R
# Does the 5hmCG deficit extend away from genes and active elements?
# Unit  one complete dyad in a matched arm, then a pair of supported regions
# Inputs  01b dyads, 03a genes, active peaks and islands, 33a PC1, 36e1 shared
#         site assignments, 36h1 primary matched windows
# Outputs  36_architecture/tables/{site_masks.rds,sites.tsv.gz,sites.rds,
#          within_regions.tsv,within_support.tsv.gz,region_masks.rds}
# Working directory  research/R. Rscript 36_architecture/section_36h4_within_windows.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/measurements.R")
source("36_architecture/megabases.R")
source("36_architecture/contrast_statistics.R")
source("36_architecture/matching.R")
source("36_architecture/within_pair_effects.R")
setDTthreads(1L)
out <- "36_architecture/tables"
genes <- fread("03_regions/tables/genes.tsv.gz")
peaks <- c("ac","atac","islands")
pc <- readRDS("33_compartments/tables/pc1_bins.rds")
grid <- readRDS(file.path(out, "grid.rds"))
sites <- readRDS(file.path(out, "regional_sites.rds"))
assays <- readRDS(file.path(out, "omics.rds"))
pairs <- readRDS(file.path(out, "window_matches.rds"))$matches$mid$pairs
minimum <- 100L
all_regions <- c(pairs$gain_idx, pairs$loss_idx)
pools <- assays$metadata[mark == "hmc", sample_id]
fields <- as.vector(rbind(paste0(pools, "_mc"), paste0(pools, "_hmc")))
stopifnot(!anyDuplicated(all_regions), length(pools) == 16L)

# The original floating-point PC1 tests are reproduced for diagnosis.
# Use the separate exact threshold results in 36h4b for biological interpretation.

# 36h4.1  Mark individual dyads by the cytosine, not the whole dyad --------
# The regulatory union extends each adult ATAC or H3K27ac peak and CpG
# island by 2 kb. Intergenic excludes any coding body. Remote excludes
# all annotated genes plus 50 kb. Long genes are at least 100 kb.
intervals <- function(x, padding = 0L) {
    expanded <- x[, .(chrom, start = pmax(0L, start - padding), end = end + padding)]
    GenomicRanges::reduce(as_bed_ranges(expanded))
}
elements <- rbindlist(lapply(peaks, function(key) {
    fread(file.path("03_regions/tables", paste0(key, ".tsv.gz")), select = c("chrom","start","end"))
}))
coding <- genes[gene_type == "protein_coding"]
masks <- list(reg = intervals(elements, 2000L), coding = intervals(coding),
              long = intervals(coding[end - start >= 100000L]), any50 = intervals(genes, 50000L))

# 36h4.2  Test within-bin changes in PC1 at both ages ---------------------
# 'follow' and 'small' select on laboratory outcomes. These restricted
# tests describe co-occurrence and cannot identify a causal step.
panel <- pc[clean == TRUE]
panel[, idx := megabase_index(chrom, start, grid)]
panel <- panel[idx %in% all_regions, .(idx, chrom, start, end, adult_ctrl, adult_mut,
                       P13_ctrl, P13_mut, adult_change, P13_change)]
panel[, direction := ifelse(idx %in% pairs$gain_idx, 1L, -1L)]
panel[, follow := (adult_ctrl - P13_ctrl) * direction > 0 & (adult_mut - P13_mut) * direction > 0]
panel[, small := abs(adult_change) < .10 & abs(P13_change) < .10]
print(panel[, .N, by = .(follow, small)])
saveRDS(list(annotations = masks, panel = panel), file.path(out, "region_masks.rds"))

# 36h4.3  Measure each mark on each subset before forming either ratio ----
# The 36e1 row numbers recover all 16 libraries on common positions.
# Sum individual percentages within each arm in ascending genomic order.
membership <- details <- list()
for (ch in paste0("chr", 1:19)) {
    common <- sites[[ch]]
    selected <- which(common$idx %in% all_regions)
    idx <- common$idx[selected]
    where <- common$site_row[selected]
    original <- read_sites(ch)
    stopifnot(identical(dimnames(original$milli)[[2]], pools), all(original$common[where]))
    position <- original$pos[where]
    query <- GRanges(ch, IRanges(position + 1L, width = 1L))
    near <- lapply(masks, function(m) countOverlaps(query, m, ignore.strand = TRUE) > 0L)
    sub <- panel[chrom == ch]
    enclosing <- match(position %/% 25000L, sub$start %/% 25000L)
    stopifnot(!anyNA(enclosing), all(sub$idx[enclosing] == idx))
    follow <- sub$follow[enclosing]
    small <- sub$small[enclosing]
    keep <- list(all = rep(TRUE, length(position)), reg = near$reg, outside = !near$reg,
         coding = near$coding, long = near$long, intergenic = !(near$reg | near$coding),
         remote = !(near$reg | near$any50), follow = follow, small = small, follow_small = follow & small)
    membership[[ch]] <- list(row = where, idx = idx, masks = keep)
    rates <- cbind(original$milli[where, , "mc"], original$milli[where, , "hmc"]) / 10
    colnames(rates) <- c(paste0(pools, "_mc"), paste0(pools, "_hmc"))
    rates <- rates[, fields]
    for (label in names(keep)) {
        use <- keep[[label]]
        if (!any(use)) next
        keys <- sort(unique(idx[use]))
        group <- match(idx[use], keys)
        n <- tabulate(group, length(keys))
        means <- rowsum(rates[use, , drop = FALSE], group, reorder = TRUE) / n
        if (label == "all") {
            regional <- match(keys, assays$values$idx)
            expected <- as.matrix(assays$values[regional, ..fields])
            stopifnot(all(n == assays$n_common[regional]), max(abs(means - expected)) < 1e-6)
        }
        details[[length(details) + 1L]] <- cbind(as.data.table(means), idx = keys, sites = n, mask = label)
    }
    cat(ch, length(where), "dyads in paired windows\n")
}
detail <- rbindlist(details)
saveRDS(membership, file.path(out, "site_masks.rds"))
saveRDS(detail, file.path(out, "sites.rds"))
write_precise(detail, file.path(out, "sites.tsv.gz"))

# 36h4.4  Reapply the coverage threshold separately in each mask ----------
# Dropping an unsupported arm drops its partner. The denominators therefore
# differ between masks. The effect of a mask cannot be isolated by simply
# subtracting two estimates from different sets of pairs.
estimates <- within_pair_effects(detail, pairs, pools, minimum)
results <- estimates$results
print(results[measure == "hmc" & contrast == "interaction", .(mask, pairs, sites, estimate, lo, hi, chr_lo, chr_hi)])
write_precise(estimates$support, file.path(out, "within_support.tsv.gz"))
write_precise(results, file.path(out, "within_regions.tsv"))
cat("Saved all per-dyad memberships, region means and comparisons in", out, "\n")
