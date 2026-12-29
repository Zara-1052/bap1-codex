# 32_promoters/region_marks.R
# Attach independently defined activities and mark measurements.
source("32_promoters/contact_intervals.R")

# Accumulate one observation per group at a time, tracking the small
# remainders of the previous sums. This matches the original grouped
# means even where small differences in the final bit can split ties.
group_totals <- function(index, values, number) {
    if (!length(index)) return(matrix(0, number, ncol(values)))
    counts <- tabulate(index, number)
    stopifnot(!is.unsorted(index), sum(counts) == nrow(values))
    total <- remainder <- matrix(0, number, ncol(values))
    start <- cumsum(counts) - counts
    for (position in seq_len(max(counts))) {
        selected <- which(counts >= position)
        previous <- total[selected, , drop = FALSE]
        adjusted <- values[start[selected] + position, , drop = FALSE] - remainder[selected, , drop = FALSE]
        updated <- previous + adjusted
        remainder[selected, ] <- (updated - previous) - adjusted
        total[selected, ] <- updated
    }
    colnames(total) <- colnames(values)
    total
}

# Return count, mean control concentration and mean fold across overlapping
# peaks. Regions with no overlapping peak get n = 0 and explicit zero fillers.
peak_summary <- function(intervals, peaks, label) {
    links <- GenomicRanges::findOverlaps(as_bed_ranges(intervals), as_bed_ranges(peaks), ignore.strand = TRUE)
    i <- S4Vectors::queryHits(links)
    j <- S4Vectors::subjectHits(links)
    # The original overlap join emitted peaks starting in the interval
    # before peaks entering it from the left, then used coordinate order.
    k <- base::order(i, peaks$start[j] < intervals$start[i], peaks$start[j], peaks$end[j], j)
    count <- tabulate(i, nrow(intervals))
    sums <- group_totals(i[k], cbind(peaks$Conc_ctrl[j[k]], peaks$Fold[j[k]]), nrow(intervals))
    values <- cbind(count, sums / pmax(count, 1L))
    colnames(values) <- paste(label, c("n", "ctrl", "change"), sep = "_")
    as.data.table(values)
}

# Sum eligible candidate activities by their midpoint bin. The regulatory
# group includes both genic and intergenic non-promoter candidates.
candidate_signal <- function(grid, elements) {
    selected <- list(prom = elements$class == "promoter", reg = elements$class != "promoter",
                     strict = elements$class != "promoter" & elements$away_tss,
                     intergenic = elements$class == "intergenic" & elements$away_tss)
    basic <- c("act_wt", "act_ko")
    replicates <- c(paste0("ac", 1:5, "_wt"), paste0("ac", 1:5, "_ko"))
    for (group in names(selected)) {
        fields <- if (group == "reg") c(basic, "atac_wt", "atac_ko", "ac_wt", "ac_ko", replicates) else basic
        x <- elements[clean & selected[[group]]]
        index <- grid[x, on = .(chrom, bin = ebin), which = TRUE]
        stopifnot(!anyNA(index))
        row_order <- base::order(index, method = "radix")
        bin_id <- unique(index[row_order])
        group_id <- match(index[row_order], bin_id)
        totals <- as.data.table(group_totals(group_id, as.matrix(x[row_order, ..fields]), length(bin_id)))
        totals[, n := tabulate(group_id, length(bin_id))]
        index <- bin_id
        for (field in c(fields, "n")) {
            values <- if (field == "n") integer(nrow(grid)) else numeric(nrow(grid))
            values[index] <- totals[[field]]
            grid[, (paste0(group, "_", field)) := values]
        }
    }
    grid
}
# Nearest candidates have a separate local aggregate. Distances of exactly
# 20 kb are excluded. More distant pairs are tested in contact coordinates.
local_activity <- function(genes, elements) {
    x <- elements[clean & class != "promoter"]
    region <- genes[, .(chrom, start = tss - 19999L, end = tss + 20000L)]
    centers <- x[, .(chrom, start = mid, end = mid + 1L)]
    links <- GenomicRanges::findOverlaps(as_bed_ranges(region), as_bed_ranges(centers))
    i <- S4Vectors::queryHits(links)
    j <- S4Vectors::subjectHits(links)
    stopifnot(all(abs(x$mid[j] - genes$tss[i]) < 20000L))
    fields <- c("ac_wt", "ac_ko", "atac_wt", "atac_ko", "act_wt", "act_ko")
    k <- base::order(i, x$mid[j], j)
    result <- group_totals(i[k], as.matrix(x[j[k], ..fields]), nrow(genes))
    colnames(result) <- paste0("local_", fields)
    cbind(data.table(local_n = tabulate(i, nrow(genes))), as.data.table(result))
}
