# 38_gene_contacts/section_38c_grid.R
# Where does the same gene compete with a different gene at equal distance?
# Unit  one 5 kb position, then a focal bin and its two opposite partners
# Inputs  38a genic calls and corrected spans, 38b control map support
# Outputs  tables/grid.rds, bin_decisions.rds, opportunities.rds, grid_coverage.tsv
# Working directory  research/R. Rscript 38_gene_contacts/section_38c_grid.R

source("38_gene_contacts/sites.R")
source("38_gene_contacts/site_means.R")
out <- gene_table_dir
all_bins <- readRDS(file.path(out, "map_support.rds"))
all_genes <- readRDS(file.path(out, "genes.rds"))
bin_bp <- 5000L
minimum_CGs <- 10L
exclude_TSS <- 2000L
offsets <- 4:100
example_gene <- "Kirrel3"

# 38c.1  A full body interval must be beyond the promoter -------------------
# Distance is strictly greater than 2,000 bases from the annotated TSS.
# The stricter whole flag adds a complete flanking bin on either side.
body_bins <- function(ch) {
    g <- all_genes[chrom == ch & keep == TRUE][order(start)]
    b <- all_bins[chrom == ch, .(chrom, start, end, valid, safe3, safe3_all)]
    b[, bin := start %/% bin_bp]
    stopifnot(all(b$bin == seq_len(nrow(b)) - 1L), all(diff(b$start) == bin_bp))
    left <- g$start + (exclude_TSS + 1L) * (g$strand == "+")
    right <- g$end - (exclude_TSS + 1L) * (g$strand == "-")
    previous <- findInterval(b$start, g$start)
    i <- pmax(1L, previous)
    b[, body := previous > 0 & start >= left[i] & end <= right[i] & end - start == bin_bp]
    b[, gene := ifelse(body, g$row_id[i], -1L)]
    b[, whole := body & start >= left[i] + bin_bp & end <= right[i] - bin_bp]
    b
}

# 38c.2  CpGs receive equal weight within each library ----------------------
# The share used later is a ratio of bin means. We need a positive typed
# denominator in every adult pool, even for bins used to study total CG.
bin_measurements <- function(b, sites) {
    site_bin <- sites$pos %/% bin_bp
    n <- tabulate(site_bin + 1L, nbins = nrow(b))
    candidate <- b$body & n >= minimum_CGs
    selected <- candidate[site_bin + 1L]
    stopifnot(all(sites$gene[selected] == b$gene[site_bin[selected] + 1L]))
    means <- site_means(as.matrix(sites[selected, ..fields]), site_bin[selected])
    stopifnot(all(means$ids == b$bin[candidate]), all(means$n == n[candidate]))
    typed <- means$means[, paste0("M", 8:15)] + means$means[, paste0("H", 8:15)]
    b[, n := n]
    b[, positive := FALSE]
    b[candidate, positive := rowSums(typed > 0) == 8L]
    b[, use := safe3 & body & n >= minimum_CGs & positive]
    list(bins = b, measured = cbind(b[candidate, .(chrom, start, gene, whole, n)], as.data.table(means$means)))
}

# 38c.3  One separation at a time, require exactly one same-gene arm --------
# R rows are one-based. The center, same and other fields saved below
# are zero-based bin numbers within their chromosome.
opposite_partners <- function(b, distance) {
    center <- which(b$use)
    center <- center[center > distance & center + distance <= nrow(b)]
    center <- center[b$use[center - distance] & b$use[center + distance]]
    left_same <- b$gene[center - distance] == b$gene[center]
    right_same <- b$gene[center + distance] == b$gene[center]
    keep <- xor(left_same, right_same)
    center <- center[keep]
    direction <- ifelse(left_same[keep], -distance, distance)
    same <- center + direction
    other <- center - direction
    stopifnot(all(b$gene[center] == b$gene[same]), all(b$gene[center] != b$gene[other]))
    data.table(center = b$bin[center], same = b$bin[same], other = b$bin[other],
        focal = b$gene[center], partner = b$gene[other],
        inside15 = b$whole[center] & b$whole[same] & b$whole[other])
}

# 38c.4  Inspect one gene before collecting the grid ------------------------
example <- all_genes[name == example_gene & keep == TRUE]
site <- read_genic(example$chrom)
print(head(site[gene == example$row_id, .(pos, bin = pos %/% bin_bp, M8, H8, T8)]))
one_chromosome <- bin_measurements(body_bins(example$chrom), site)
print(head(one_chromosome$bins[gene == example$row_id]))
nearest <- opposite_partners(one_chromosome$bins, min(offsets))
cat("At 20 kb the example has", nearest[focal == example$row_id | partner == example$row_id, .N], "eligible triplets.\n")
# A gene may require greater separation to reach another eligible coding span.
example_options <- rbindlist(lapply(offsets, function(j) {
    opposite_partners(one_chromosome$bins, j)[focal == example$row_id | partner == example$row_id]
}))
print(head(example_options[, distance_kb := abs(same - center) * bin_bp / 1000L]))

# 38c.5  Allow a bin to enter on any arm, then count it only once -----------
# The contact direction, H2AK119ub calls and DNA changes play no role in
# sampling. A gene can be both someone's partner and the focal gene.
decisions <- grid <- triples <- coverage <- list()
for (ch in autosomes) {
    x <- if (ch == example$chrom) one_chromosome else bin_measurements(body_bins(ch), read_genic(ch))
    b <- x$bins
    t <- rbindlist(lapply(offsets, function(j) opposite_partners(b, j)))
    stopifnot(all(t$same + t$other == 2L * t$center), !anyDuplicated(t, by = c("center", "same", "other")))
    t[, chrom := ch]
    needed <- unique(c(t$center, t$same, t$other))
    b[, seen := bin %in% needed]
    stopifnot(all(b$use[b$seen]))
    decisions[[ch]] <- b
    triples[[ch]] <- t
    grid[[ch]] <- x$measured[start %/% bin_bp %in% needed]
    coverage[[ch]] <- data.table(chrom = ch, bins = nrow(b), contacts = sum(b$valid), tested = sum(b$use),
        seen = length(needed), triples = nrow(t), genes = uniqueN(t$focal))
    print(coverage[[ch]])
}
grid <- rbindlist(grid)
triples <- rbindlist(triples)
decisions <- rbindlist(decisions)
stopifnot(!anyDuplicated(grid, by = c("chrom", "start")), nrow(grid) == sum(decisions$seen))
cat(nrow(triples), "eligible comparisons,", nrow(grid), "unique bins,", uniqueN(grid$gene), "genes in any arm\n")
print(decisions[gene == example$row_id, .(bins = .N, safe = sum(safe3), enough_CGs = sum(n >= minimum_CGs),
      typed = sum(positive), tested = sum(use), seen = sum(seen))])
print(head(grid[gene == example$row_id, .(chrom, start, n, M8, H8, T8, share = 100 * H8 / (H8 + M8))]))
saveRDS(grid, file.path(out, "grid.rds"))
saveRDS(decisions, file.path(out, "bin_decisions.rds"))
saveRDS(triples, file.path(out, "opportunities.rds"))
fwrite(rbindlist(coverage), file.path(out, "grid_coverage.tsv"), sep = "\t")
cat("Saved the complete grid, eligible triplets and sampling decisions in", out, "\n")
