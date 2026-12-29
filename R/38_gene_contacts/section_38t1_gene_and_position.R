# 38_gene_contacts/section_38t1_gene_and_position.R
# Does the paired DNA response recur across genes or at particular positions?
# Unit  one eligible 5 kb interval and one contrast per adult pool stratum
# Inputs  38c grid and 38f1 genes with external H3K27ac measurements
# Outputs  tables/synthesis/{covariance,tail_positions,tail_means,tail_effects}.tsv[.gz]
# Working directory  research/R
# Rscript 38_gene_contacts/section_38t1_gene_and_position.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("38_gene_contacts/outcomes.R")
source("38_gene_contacts/scale_models.R")
setDTthreads(1L)
input <- "38_gene_contacts/tables"
folder <- file.path(input,"synthesis")
dir.create(folder, showWarnings = FALSE)
grid <- readRDS(file.path(input,"grid.rds"))
measured <- readRDS(file.path(input,"scale_input.rds"))
pools <- c("F1","F2","M1","M2")
keys <- c("chrom","start","gene")

# 38t1.1  Pair mutant and control values within each adult stratum ----------
# Convert a ratio to a share within each pool and position before
# differences are taken. The two batches each contain female and male pools.
dna <- bin_chemistry(grid)
stopifnot(all(dna$M + dna$H > 0), min(dna$T - dna$M - dna$H) > -1e-4)
changes <- lapply(dna, function(z) {
    paired <- z[,5:8] - z[,1:4]
    colnames(paired) <- pools
    paired
})
grid[, size := .N, by = gene]
enough <- grid$size >= 6L
example <- which(enough)[1]
print(grid[example, .(chrom,start,gene,n,size)])
print(changes$F[example,])

# 38t1.2  Center each batch and average within a gene -----------------------
# Each gene receives total weight one. The between-gene covariance is
# the mean product of the centered gene means. Its ratio to the mean
# product at individual positions gives the reproducible share between genes.
share_between <- function(a, b, gene, mass) {
    a <- a - weighted.mean(a, mass)
    b <- b - weighted.mean(b, mass)
    gene_means <- data.table(gene, a, b)[, .(x = mean(a), y = mean(b)), by = gene]
    between <- mean(gene_means$x * gene_means$y)
    total <- weighted.mean(a * b, mass)
    stopifnot(total > 0)
    between / total
}
partition <- list()
for (mark in names(changes)) {
    value <- changes[[mark]]
    first <- (value[,1] + value[,3]) / 2
    second <- (value[,2] + value[,4]) / 2
    parts <- vapply(0:19, function(omit) {
        keep <- enough & grid$chrom != paste0("chr",omit)
        share_between(first[keep], second[keep], grid$gene[keep], 1/grid$size[keep])
    }, 0.0)
    interval <- genomic_interval(parts)
    partition[[mark]] <- cbind(data.table(mark, bins = sum(enough), genes = uniqueN(grid$gene[enough]),
        mean = interval[1], lo = interval[2], hi = interval[3]),
        as.data.table(as.list(setNames(parts, paste0("omit",0:19)))))
}
covariance <- rbindlist(partition)
print(covariance[, .(mark, bins, genes, mean, lo, hi)])
write_precise(covariance, file.path(folder,"covariance.tsv"))

# 38t1.3  Rank local acetylation independently in each gene ----------------
# The 38f1 reference expression requirement now removes some genes.
# Use the first occurrence for a tie at either end. A tail contains
# floor(N/5) positions, with no matching on starting chemistry here.
stopifnot(!anyDuplicated(grid, by = keys), !anyDuplicated(measured, by = keys))
index <- grid[measured, on = keys, which = TRUE]
stopifnot(!anyNA(index), all(enough[index]))
positions <- measured[, .(gene, chrom, start, ac20)]
positions[, rank_high := rank(-ac20, ties.method = "first"), by = gene]
positions[, rank_low := rank(ac20, ties.method = "first"), by = gene]
positions[, per_side := .N %/% 5L, by = gene]
stopifnot(!any(positions$rank_low <= positions$per_side & positions$rank_high <= positions$per_side))
positions[, side := fcase(rank_low <= per_side, "low", rank_high <= per_side, "high", default = "middle")]
cat(uniqueN(grid$gene[enough]) - uniqueN(positions$gene), "genes outside the expression-qualified group\n")
print(positions[, .(positions = .N, genes = uniqueN(gene)), by = side])
write_precise(positions, file.path(folder,"tail_positions.tsv.gz"))

# 38t1.4  Give each gene one high and one low mean -------------------------
# Keeping the four contrasts per gene allows us to check the independently
# stored batch means before pooling. Positive T gaps describe gains at
# the higher extreme relative to its own gene's lower extreme.
per_gene <- effects <- list()
for (mark in names(changes)) {
    y <- changes[[mark]][index,]
    saved <- as.matrix(measured[, paste0(mark,1:2), with = FALSE])
    direct <- cbind((y[,1] + y[,3])/2, (y[,2] + y[,4])/2)
    stopifnot(max(abs(saved - direct)) < 1e-10)
    data <- cbind(positions, as.data.table(y))
    extremes <- data[side != "middle", lapply(.SD, mean), by = .(gene, chrom, side), .SDcols = pools]
    extremes[, mark := mark]
    extremes[, effect := rowMeans(.SD), .SDcols = pools]
    stopifnot(all(extremes[, .N, by = gene]$N == 2L))
    per_gene[[mark]] <- extremes
    for (label in c("low","high")) {
        d <- extremes[side == label]
        omits <- vapply(0:19, function(k) mean(d$effect[d$chrom != paste0("chr",k)]), 0.0)
        interval <- genomic_interval(omits)
        effects[[paste(mark,label)]] <- cbind(data.table(feature = mark, side = label, genes = nrow(d),
             estimate = interval[1], lo = interval[2], hi = interval[3]),
             d[, lapply(.SD,mean),.SDcols = pools])
    }
}
gene_means <- rbindlist(per_gene)
tail_effects <- rbindlist(effects)
gap <- dcast(gene_means[mark == "T"], gene + chrom ~ side, value.var = "effect")
print(gap[, .(positive = sum(high > low), exceeds_one = sum(high - low > 1),
              below_minus_one = sum(high - low < -1))])
print(tail_effects)
write_precise(gene_means, file.path(folder, "tail_means.tsv.gz"))
write_precise(tail_effects, file.path(folder,"tail_effects.tsv"))
cat("Saved gene-level rankings and covariances in", folder, "\n")
