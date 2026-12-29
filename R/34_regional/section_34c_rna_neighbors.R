# 34_regional/section_34c_rna_neighbors.R
# Does RNA inside a 25 kb region differ from RNA in the surrounding neighborhood?
# Unit  a 25 kb eligible bin with counts from 14 adult nuclear RNA libraries
# Inputs  34a counts and 34b TMM library sizes, log CPM values and coordinates
# Outputs  34_regional/tables/rna25_coverage.rds, rna25_coverage_ordered.rds and rna25_neighbors.tsv.gz
# Working directory  research/R. Rscript 34_regional/section_34c_rna_neighbors.R

suppressPackageStartupMessages(library(data.table))
source("shared/decimal_input.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "34_regional/tables"
bins <- as.data.table(tsv_decimal(file.path(out, "rna_bin_logcpm.tsv.gz")))
libraries <- as.data.table(tsv_decimal(file.path(out, "rna_bin_libraries.tsv")))
counts <- fread(file.path(out, "rna_bin_counts.tsv.gz"))
keys <- c("chrom", "start", "end")
radii <- c(100000L, 500000L)
offset <- .1
np <- reticulate::import("numpy", convert = FALSE)

# 34c.1  Keep local log CPM and a ratio of mean coverages distinct ---------
# The first uses edgeR's scaled prior. The second adds 0.1 after averaging
# the raw counts per million using the same effective library sizes.
stopifnot(!anyDuplicated(bins, by = keys), !anyDuplicated(counts, by = keys),
          identical(libraries$sample, c(paste0("RNAseqLateCtrl", 1:7), paste0("RNAseqLateMut", 1:7))))
match_rows <- counts[bins, on = keys, which = TRUE]
if (anyNA(match_rows)) { print(bins[which(is.na(match_rows))[1]]); stop("Missing RNA bin") }
raw <- as.matrix(counts[match_rows, libraries$sample, with = FALSE])
stopifnot(all(rowSums(raw) == bins$counts))
cpm <- sweep(raw * 1e6, 2L, libraries$effective, "/")
ctrl <- 1:7
mut <- 8:14
coverage <- bins[, .(chrom, start, end, cov_count = counts, cov_mean = avg,
                      cov_change = difference, cov_var = log1p(variance))]
coverage[, cov_log := log2(rowMeans(cpm) + offset)]
coverage[, cov_logfold := log2((rowMeans(cpm[, mut]) + offset) / (rowMeans(cpm[, ctrl]) + offset))]
coverage[, cov_nonzero := rowSums(raw > 0L)]
# The later tree sensitivity distinguishes ties in 14-library means.
# Preserve a second copy with the original double summation and logarithm
# order. No samples, sites or scaling constants change.
ordered <- copy(coverage)
ordered_mean <- function(x) Reduce("+", as.list(as.data.frame(x))) / ncol(x)
ordered_log2 <- function(x) array_from_file(np$log2(np$asfortranarray(x)))
ordered[, cov_var := array_from_file(np$log1p(np$array(bins$variance)))]
ordered[, cov_log := ordered_log2(ordered_mean(cpm) + offset)]
ordered[, cov_logfold := ordered_log2((ordered_mean(cpm[,mut]) + offset) / (ordered_mean(cpm[,ctrl]) + offset))]
print(coverage[which.max(cov_count)])
print(quantile(coverage$cov_count, c(0, .1, .25, .5, .75, .9, 1)))

# 34c.2  Exclude the focal bin from its own neighborhood ------------------
# Include eligible bins with starts within the radius in either direction.
# A masked gap is not another zero. No neighbors gives zero mean raw CPM
# and log2(0.1) after adding the declared offset.
neighbors <- bins[, ..keys]
for (radius in radii) {
    average <- matrix(0, nrow(bins), ncol(cpm))
    support <- integer(nrow(bins))
    for (ch in unique(bins$chrom)) {
        i <- which(bins$chrom == ch)
        position <- bins$start[i]
        stopifnot(all(diff(position) > 0))
        before <- findInterval(position - radius, position, left.open = TRUE)
        through <- findInterval(position + radius, position)
        n <- through - before - 1L
        support[i] <- n
        input <- cpm[i, , drop = FALSE]
        # Preserve historical double-precision addition order. Extra
        # precision in a prefix sum can alter a nearly empty neighborhood.
        prefix <- rbind(0, array_from_file(np$cumsum(np$array(input), axis = 0L, dtype = "float64")))
        total <- prefix[through + 1L, ] - prefix[before + 1L, ] - input
        average[i, ] <- pmax(0, total / pmax(n, 1L))
    }
    expression <- log2(average + offset)
    prefix <- paste0("near_", radius %/% 1000L)
    baseline <- rowMeans(expression)
    change <- rowMeans(expression[, mut]) - rowMeans(expression[, ctrl])
    coverage[, (paste0(prefix, c("_mean", "_change", "_interaction"))) :=
                    list(baseline, change, change * baseline)]
    release <- ordered_log2(average + offset)
    level <- ordered_mean(release)
    delta <- ordered_mean(release[,mut]) - ordered_mean(release[,ctrl])
    ordered[, (paste0(prefix, c("_mean", "_change", "_interaction"))) :=
                    list(level, delta, delta * level)]
    neighbors[, (paste0(prefix, "_n")) := support]
    cat(radius, "bp,", sum(support == 0L), "isolated eligible bins\n")
}
stopifnot(!anyNA(coverage))
for (field in setdiff(names(coverage), keys)) {
    stopifnot(max(abs(coverage[[field]] - ordered[[field]])) < 1e-10)
}
saveRDS(coverage, file.path(out, "rna25_coverage.rds"))
saveRDS(ordered, file.path(out, "rna25_coverage_ordered.rds"))
fwrite(neighbors, file.path(out, "rna25_neighbors.tsv.gz"), sep = "\t")
cat("Saved local RNA and both surrounding contrasts for", nrow(coverage), "bins in", out, "\n")
