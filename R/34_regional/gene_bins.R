# 34_regional/gene_bins.R
# Calculate a gene's contribution to a 25 kb interval and to a
# competing nearest-start assignment. Coordinates refer to mm10.
source("32_promoters/region_marks.R")
source("shared/formats.R")
rna_log1p <- function(x) {
    np <- reticulate::import("numpy",convert = FALSE)
    value <- array_from_file(np$log1p(np$array(x)))
    stopifnot(max(abs(value - log1p(x))) < 1e-12)
    value
}

# Every overlap contributes its full width. If two genes overlap each
# other as well, a base can contribute twice. The denominator therefore
# measures annotated length with multiplicity and can exceed the bin width.
local_rna <- function(d, genes) {
    hits <- GenomicRanges::findOverlaps(as_bed_ranges(d),as_bed_ranges(genes),ignore.strand = TRUE)
    i <- S4Vectors::queryHits(hits)
    j <- S4Vectors::subjectHits(hits)
    # A start inside the bin appeared before a locus entering from the
    # left in the original overlap traversal. Preserve this order at ties.
    key <- order(i, genes$start[j] < d$start[i],genes$start[j],genes$end[j],j)
    i <- i[key]
    j <- j[key]
    width <- pmin(d$end[i],genes$end[j]) - pmax(d$start[i],genes$start[j])
    stopifnot(all(width > 0))
    abundance <- genes$strength[j]
    change <- genes$change[j]
    totals <- group_totals(i, cbind(bp = width, exp = abundance * width,
                    delta = change * width, mass = (change * width) * abundance), nrow(d))
    denominator <- pmax(totals[,"bp"],1)
    result <- data.table(n = tabulate(i, nrow(d)), den = totals[,"bp"] / 25000,
        exp = totals[,"exp"]/denominator, delta = totals[,"delta"]/denominator, mass = totals[,"mass"]/denominator,
        raw = 0, best = 0)
    # Keep the original and abundance-shrunken change of the most
    # abundant overlapping gene. No overlap means a count and value of zero.
    by_signal <- order(i, -abundance, seq_along(i))
    first <- by_signal[!duplicated(i[by_signal])]
    result[i[first], raw := genes$effect[j[first]]]
    result[i[first], best := change[first]]
    overlaps <- data.table(bin = i, gene = j, bases = width, most_abundant = seq_along(i) %in% first)
    list(scores = result, overlaps = overlaps)
}

# Search in sorted first-base coordinates, keeping exactly one locus.
# At equal distance the upstream genomic coordinate wins. At duplicate
# starts retain the source integer quicksort ordering, including ties.
nearest_rna <- function(d, genes) {
    np <- reticulate::import("numpy",convert = FALSE)
    nearest <- integer(nrow(d))
    tie <- duplicate <- logical(nrow(d))
    for (ch in unique(d$chrom)) {
        rows <- which(d$chrom == ch)
        selected <- which(genes$chrom == ch)
        order <- array_from_file(np$argsort(np$array(genes$tss[selected],dtype = "int64"),kind = "quicksort"))
        loci <- selected[order + 1L]
        pos <- genes$tss[loci]
        midpoint <- d$start[rows] + 12500L
        before <- findInterval(midpoint,pos,left.open = TRUE)
        a <- pmax(1L,before)
        b <- pmin(length(pos),before + 1L)
        left <- abs(pos[a] - midpoint)
        right <- abs(pos[b] - midpoint)
        chosen <- ifelse(left <= right,a,b)
        nearest[rows] <- loci[chosen]
        tie[rows] <- a != b & left == right
        multiple <- duplicated(pos) | duplicated(pos,fromLast = TRUE)
        duplicate[rows] <- multiple[chosen]
    }
    distance <- abs(genes$tss[nearest] - (d$start + 12500L))
    stopifnot(all(nearest > 0L),all(genes$chrom[nearest] == d$chrom))
    scores <- data.table(distance = rna_log1p(distance), nearest = genes$change[nearest],
        nearExp = genes$strength[nearest], weighted = genes$change[nearest] / (1 + distance/50000))
    list(scores = scores, lookup = data.table(gene = nearest,distance_bp = distance,
                                              equal_distance = tie,duplicate_tss = duplicate))
}

gene_scores <- function(d, genes, label) {
    x <- copy(genes)
    x[, strength := rna_log1p(expression)]
    # Shrink the fold change toward zero for genes with low abundance.
    x[, change := effect * expression / (expression + 20)]
    body <- local_rna(d,x)
    nearest <- nearest_rna(d,x)
    scores <- cbind(body$scores,nearest$scores)
    setnames(scores,paste(label,names(scores),sep = "_"))
    stopifnot(!anyNA(scores))
    list(scores = scores, genes = x, overlaps = body$overlaps, nearest = nearest$lookup)
}
