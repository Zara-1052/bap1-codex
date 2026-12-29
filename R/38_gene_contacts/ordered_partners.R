# 38_gene_contacts/ordered_partners.R
# For 38v1–2. Contact sums keep the three equal-weight libraries separate
# until the two candidate arm scores use exactly the same denominator.
source("38_gene_contacts/outcomes.R")
source("38_gene_contacts/scale_models.R")
source("shared/precision.R")
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

map_totals <- function(rows, age, genotype) {
    sample <- paste(age, genotype, paste0("M",1:3), sep="_")
    score <- function(arm) {
        x <- as.matrix(rows[,paste(sample,"ice_area",arm,sep="_"),with=FALSE])
        stopifnot(all(is.finite(x)),min(x)>=0)
        x[,1] + x[,2] + x[,3]
    }
    data.table(same=score("same"),other=score("other"))
}

# Rank mass at a tied value is all mass at smaller values plus one half
# of the tie group. Normalize after restoring the order of observations.
standard_rank <- function(x, weight) {
    order <- order(x,method="radix")
    bins <- rle(x[order])$lengths
    groups <- rep.int(seq_along(bins), bins)
    mass <- as.vector(rowsum(weight[order],groups,reorder=FALSE))
    mid <- cumsum(mass) - mass/2
    ranks <- numeric(length(x))
    ranks[order] <- mid[groups]
    centered <- ranks - weighted.mean(ranks,weight)
    centered / sqrt(weighted.mean(centered^2,weight))
}

# For one score subset use each focal gene once in total. Return each
# direction of batch assignment and their equal-weight average. The
# absolute-error comparison gives half credit to a tied pair.
measure_partners <- function(index, gene, changes) {
    n <- tabulate(gene+1L)
    w <- 1/n[gene+1L]
    stopifnot(nrow(index)==length(w),abs(sum(w)-uniqueN(gene))<1e-8)
    opposite <- function(batch) {
        x <- changes[index[,1],batch]
        same <- changes[index[,2],3L-batch]
        other <- changes[index[,3],3L-batch]
        first <- standard_rank(x,w)
        matched <- standard_rank(same,w)
        outside <- standard_rank(other,w)
        close <- .5 + .5 * sign(abs(other-x) - abs(same-x))
        c(rho_same=weighted.mean(first*matched,w), rho_other=weighted.mean(first*outside,w),
          rho_gap=weighted.mean(first*(matched-outside),w), closer=weighted.mean(close,w))
    }
    a <- opposite(1L)
    b <- opposite(2L)
    rbind(first=a,second=b,pooled=(a+b)/2)
}
