# 34_regional/section_34k3_spatial_scale.R
# Is the association local or a shared feature of broad chromosomal domains?
# Unit  one genomic block, one child bin, or an observed pair at a fixed distance
# Inputs  34f eligible bins and 33g3 replicate measures of trans preferences
# Outputs  34_regional/tables/axis_{scale,lags,trans}.tsv and axis_blocks.rds
# Working directory  research/R. Rscript 34_regional/section_34k3_spatial_scale.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/axis_models.R")
source("34_regional/block_means.R")
out <- "34_regional/tables"
trans_file <- "33_compartments/tables/trans/replicates.rds"
d <- regional_bins(out)
fields <- c(ub_change, pc_change, k36_change, unname(adult_dna))
labels <- c("U","P","K",dna_marks)
values <- as.matrix(d[, ..fields])
colnames(values) <- labels
stopifnot(!anyDuplicated(d, by = c("chrom","start")), all(d$start %% 25000L == 0L))
cat(nrow(d), "eligible 25 kb bins\n")

# 34k3.1  Compare block means and deviations from the same mean -----------
# A strong association between block averages can coexist with weak
# agreement among the individual bins in each block. Rerank the selected
# values separately at each scale. Keep the original physical gaps.
describe_block <- function(x, width, type) {
    colnames(x) <- labels
    rho <- cor(x, method = "spearman")
    data.table(reference = type, block_bp = width, bins = nrow(x),
               predictor = labels[1:3], as.data.table(rho[1:3, ]))
}
widths <- c(1L,2L,4L,10L,20L,40L,80L,200L)
blocks <- scale_results <- list()
for (k in widths) {
    grouped <- regional_blocks(d, fields, k)
    bp <- k * 25000L
    means <- grouped$mean[grouped$eligible, , drop = FALSE]
    scale_results[[paste(bp,"blocks")]] <- describe_block(means, bp, "block_mean")
    blocks[[as.character(bp)]] <- cbind(grouped$key, n = grouped$n, eligible = grouped$eligible)
    if (k > 1L) {
        residual <- values - grouped$mean[grouped$index, ]
        include <- grouped$eligible[grouped$index]
        scale_results[[paste(bp,"residuals")]] <- describe_block(residual[include, ], bp, "demeaned")
    }
    cat(bp, "bp,", nrow(means), "of", nrow(grouped$mean), "blocks retained\n")
}
summary <- rbindlist(scale_results)
print(summary[predictor == "P", .(reference,block_bp,bins,total,fraction)])
write_precise(summary, file.path(out,"axis_scale.tsv"))

# 34k3.2  Compare an anchor to a measured partner at a known offset -------
# Each physical edge contributes both orientations to the correlation
# and just one to the pair count. The reverse ordering has the same
# marginal values, so we can rank once and exchange the two halves.
offsets <- c(0L,1L,2L,3L,4L,5L,6L,8L,10L,12L,16L,20L,30L,40L,60L,80L,120L,200L,400L,800L)
lag_results <- edges <- list()
for (offset in offsets) {
    bp <- offset * 25000L
    query <- d[, .(chrom, start = start + bp)]
    j <- d[query, on = .(chrom,start), which = TRUE]
    i <- which(!is.na(j))
    j <- j[i]
    stopifnot(all(d$chrom[i] == d$chrom[j]), all(d$start[j] - d$start[i] == bp))
    n <- length(i)
    ranks <- apply(rbind(values[i, ], values[j, ]), 2L, rank)
    rho <- cor(ranks, ranks[c(n + seq_len(n), seq_len(n)), ])
    lag_results[[as.character(bp)]] <- data.table(bp, n, anchor = labels, as.data.table(rho))
    edges[[as.character(bp)]] <- cbind(left = i, right = j)
}
lags <- rbindlist(lag_results)
print(lags[anchor == "U", .(bp,n,total,fraction)])
write_precise(lags, file.path(out,"axis_lags.tsv"))

# 34k3.3  Does the pattern extend to contacts with other chromosomes? ------
# A 100 kb reference may have adequate local DNA and inadequate support
# from Hi-C, or the reverse. Keep both excluded populations for inspection.
grouped <- regional_blocks(d, fields, 4L)
local <- cbind(grouped$key, n = grouped$n, as.data.table(grouped$mean))[grouped$eligible]
setnames(local, "block","b100")
profiles <- readRDS(trans_file)
key <- c("chrom","b100")
stopifnot(!anyDuplicated(local, by = key), !anyDuplicated(profiles, by = key))
no_map <- local[!profiles, on = key]
no_dna <- profiles[!local, on = key, .(chrom,b100)]
joined <- profiles[local, on = key, nomatch = NULL]
stopifnot(nrow(joined) + nrow(no_map) == nrow(local), nrow(joined) + nrow(no_dna) == nrow(profiles))
cat(nrow(joined), "matched,", nrow(no_map), "without a Hi-C profile and", nrow(no_dna), "without local support\n")
methods <- c("balanced_A","balanced_AoverB","raw_AoverB","balanced_activeoverdepleted","raw_activeoverdepleted")
trans <- list()
for (method in methods) for (age in contact_ages) {
    tracks <- paste(age, hic_libraries, method, sep = "_")
    x <- as.matrix(joined[, ..tracks])
    response <- replicate_means(x[, 4:6]) - replicate_means(x[, 1:3])
    rho <- cor(response, as.matrix(joined[, ..fields]), method = "spearman")
    colnames(rho) <- labels
    trans[[paste(age,method)]] <- data.table(age, method, n_bins = length(response), as.data.table(rho))
}
trans_results <- rbindlist(trans)
print(trans_results)
write_precise(trans_results, file.path(out,"axis_trans.tsv"))
saveRDS(list(keys = d[, .(chrom,start,end)], blocks = blocks, edges = edges,
             trans = joined[, c(key,"n",fields), with = FALSE], no_map = no_map, no_dna = no_dna),
        file.path(out,"axis_blocks.rds"))
cat("Saved block, separation and trans comparisons in", out, "\n")
