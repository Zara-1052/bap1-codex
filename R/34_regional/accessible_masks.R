# 34_regional/accessible_masks.R
# Five alternative definitions of the bases to remove. All are BED
# intervals in mm10, targeting the C of the CpG on the reference strand.
source("shared/measurements.R")
source("32_promoters/contact_intervals.R")
source("34_regional/axis_models.R")

expand_sites <- function(x, bp = 2000L) {
    intervals <- x[, .(chrom,start = pmax(0L,start - bp),end = end + bp)]
    union_bed(intervals)[, ..bed_keys]
}
outside_intervals <- function(pos, mask) {
    # Count starts and exclusive ends no greater than each coordinate.
    # They agree exactly when the position is outside every interval.
    findInterval(pos,mask$start) == findInterval(pos,mask$end)
}

# Return bin-level percentages for eight adult libraries at sites marked
# 'retain'. Each observed rate from 01b is recorded in thousandths.
outside_dna <- function(rates, index, retain, bins) {
    position <- index[retain]
    count <- tabulate(position, nbins = bins)
    denominator <- 10 * count
    denominator[count == 0L] <- NA_real_
    percentages <- function(mark) {
        totals <- matrix(0,bins,8L)
        selected <- rates[retain, ,mark]
        sums <- rowsum(selected,position,reorder = FALSE)
        totals[as.integer(rownames(sums)), ] <- sums
        totals / denominator
    }
    mc <- percentages("mc")
    hmc <- percentages("hmc")
    total <- mc + hmc
    share <- 100 * (hmc / total)
    share[!is.finite(total) | total <= 0] <- NA_real_
    stopifnot(all(is.finite(share) == (is.finite(total) & total > 0)))
    result <- data.table(n = count)
    changes <- list(mc = mc,hmc = hmc,total = total,fraction = share)
    for (name in names(changes)) {
        y <- changes[[name]]
        if (name != "fraction") stopifnot(all(is.finite(y[count >= 10L, ])))
        avg <- function(x) Reduce("+",as.list(as.data.frame(x))) / ncol(x)
        result[, (name) := avg(y[,5:8]) - avg(y[,1:4])]
        if (name %in% c("total","fraction")) {
            result[, (paste0(name,"_lib",1:8)) := as.data.table(y)]
        }
    }
    result
}

# Remeasure H2AK119ub after excluding any 50 bp tile touching the
# expanded full peaks. The source tool also counted a partial terminal
# tile as a 50 bp unit. The eligible grid contains full 25 kb bins.
outside_ub <- function(ch, size, mask, tracks) {
    start <- seq.int(0L,size - 1L,50L)
    keep <- findInterval(start + 50L,mask$start,left.open = TRUE) == findInterval(start,mask$end)
    index <- start[keep] %/% 25000L + 1L
    n <- ceiling(size / 25000)
    count <- tabulate(index,nbins = n)
    result <- data.table(kept_bp = count * 50L)
    count[count == 0L] <- NA_integer_
    for (track in tracks) {
        values <- read_track(ch,track)
        stopifnot(length(values) == length(start), all(is.finite(values)))
        sums <- rowsum(values[keep],index,reorder = FALSE)
        total <- numeric(n)
        total[as.integer(rownames(sums))] <- sums[,1]
        result[, (track) := total / count]
    }
    result
}
