# 40_spatial/historical/section_40h_indexed_totals.R
# Can a pilot CpG contribute more than once if adjacent peaks overlap?
# Earlier wgbs.py defined two indexed sum helpers without calling them.
# Exercise both on the same occurrences as 40e. The published analysis
# used explicit array updates. No inference depends on these helpers.
# Unit: a CpG occurrence, band and WGBS library within an ATAC peak.
# Inputs: 40a eligible peak labels, 40c occurrences, 01b/d counts.
# Outputs: historical/indexed_totals.rds, indexed_support.tsv.
# Working directory: research/R
# Rscript 40_spatial/historical/section_40h_indexed_totals.R

source("40_spatial/center_and_flanks.R")
out <- "40_spatial/historical"
samples <- c("ctrl_3139","ctrl_3200","mut_3201","mut_3391")
anchors <- selected_anchors()
n_peaks <- nrow(anchors)

# 1. The old helper used a zero-based peak ID. Its vector ends at the
# highest observed ID. Unobserved intermediate entries must remain zero.
counts_at_peaks <- function(index,weights) {
    stopifnot(length(index)==length(weights),all(index>=0),!anyNA(index))
    if(!length(index)) return(numeric())
    total <- rowsum(matrix(weights,ncol=1L),index,reorder=FALSE)
    result <- numeric(max(index)+1L)
    result[as.integer(rownames(total))+1L] <- total[,1L]
    result
}

# 2. The other helper adds four arrays (one per library) to a named
# measurement, preserving repeated peak, band and field addresses. Work
# within each chromosome but keep the global IDs from the summit table.
add_sums <- function(counter,band,peak,values) {
    # Address is zero based. In each library a peak occupies four bins.
    address <- (band-1L)+4L*peak
    for (sample in seq_len(ncol(values))) {
        z <- counts_at_peaks(address,values[,sample])
        if(length(z)>nrow(counter)) stop("Unexpected peak index ",max(peak))
        counter[seq_along(z),sample] <- counter[seq_along(z),sample]+z
    }
    counter
}

# 3. Count the modified and total calls and the coverage-weighted evoC
# reference. An occurrence still enters two different peaks if both
# overlap its genomic position. No within-peak averaging is done here.
depth <- modified <- expected <- matrix(0,4*n_peaks,4L)
support <- list()
for (chr in chromosomes) {
    x <- atac_sites(chr,complete_only=TRUE)
    center <- x$key$idx
    stopifnot(all(anchors$row[center+1L]==x$key$row))
    distance <- abs(x$key$dist)
    zone <- 1L+(distance>200L)+(distance>500L)+(distance>2000L)
    m <- x$pilot[,paste0(samples,"_m")]
    n <- m+x$pilot[,paste0(samples,"_u")]
    # Average typed modification per pool, then across control and mutant.
    reference <- rowSums(x$fractions[,17:32])/(8*1000)
    depth <- add_sums(depth,zone,center,n)
    modified <- add_sums(modified,zone,center,m)
    expected <- add_sums(expected,zone,center,reference*n)
    per_peak <- counts_at_peaks(center,rep(1,length(center)))
    if(sum(per_peak)!=nrow(x$key)) stop("Mismatched occurrences on ",chr)
    support[[chr]] <- data.frame(chrom=chr,occurrences=nrow(x$key),
        different_positions=length(unique(x$key$pos)),peaks=sum(per_peak>0))
}
# Restore library, zone, statistic, peak order.
values <- array(c(depth,modified,expected),dim=c(4L,n_peaks,4L,3L))
values <- aperm(values,c(3,1,4,2))
print(do.call(rbind,support))
print(values[,,1,1])
saveRDS(values,file.path(out,"indexed_totals.rds"))
write_precise(do.call(rbind,support),file.path(out,"indexed_support.tsv"))
cat("Saved pilot totals across",n_peaks,"fixed peaks in",out,"\n")
