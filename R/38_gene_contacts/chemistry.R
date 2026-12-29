# 38_gene_contacts/chemistry.R
# Helpers for comparisons on identical CpGs. One row is a site. An
# observation at only one strand is a different design from the dyad.
source("38_gene_contacts/scale_data.R")
source("38_gene_contacts/scale_models.R")

# For each named library return two columns per site in a three-dimensional
# array [site, library, strand]. The two returned arrays are counts.
strand_measurements <- function(sites, samples) {
    extract <- function(measure) {
        values <- array(0, c(nrow(sites), length(samples), 2L),
                         dimnames = list(NULL, samples, c("p", "m")))
        for (id in samples) for (strand in c("p", "m")) {
            values[, id, strand] <- sites[[paste(id, strand, measure, sep = "_")]]
        }
        values
    }
    modified <- extract("mod")
    n <- extract("n")
    stopifnot(!anyNA(n), !anyNA(modified), min(modified) >= 0, all(n >= modified))
    list(m = modified, n = n)
}
evoc_total <- function(sites) {
    adult <- as.matrix(sites[, paste0("T", 8:15), with = FALSE])
    adult[, 5:8] - adult[, 1:4]
}

# For a fixed, already assayed set of CpGs, use one weighting scheme
# for all chemical endpoints. An omitted chromosome can change both tail
# denominators, so compute weighted sums for both arms each time.
weighted_tail <- function(values, selected, gene, chromosome, equal_gene) {
    g <- gene[selected]
    w <- if (equal_gene) 1 / tabulate(g + 1L)[g + 1L] else rep(1, length(g))
    expected <- if (equal_gene) uniqueN(g) else length(g)
    stopifnot(abs(sum(w) - expected) < 1e-8)
    v <- cbind(mass = w, values[selected, , drop = FALSE] * w)
    subtotal <- rowsum(v, chromosome[selected], reorder = FALSE)
    totals <- matrix(0, 19L, ncol(v), dimnames = list(NULL, colnames(v)))
    totals[as.integer(rownames(subtotal)), ] <- subtotal
    complete <- colSums(totals)
    omitted <- rbind(complete, -sweep(totals, 2, complete, "-"))
    stopifnot(all(omitted[, 1] > 0))
    omitted[, -1, drop = FALSE] / omitted[, 1]
}

# The group must span at least 10 chromosomes and have at least 30 sites
# in each tail. In the matched-gene comparison require 30 genes as well.
# Record uninformative groups explicitly. A second arm never borrows sites.
chemical_comparisons <- function(sites, values, labels) {
    values <- as.matrix(values)
    stopifnot(all(is.finite(values)), nrow(values) == nrow(sites))
    gene <- sites$gene
    chromosome <- as.integer(sub("chr", "", sites$chrom))
    results <- selection <- list()
    for (ranking in two_scores) {
        side <- sites[[paste0(ranking, "_tail")]]
        top <- sites[[paste0(ranking, "_q")]] == 5L
        for (method in c("paired_genes", "sites")) {
            paired <- method == "paired_genes"
            by_group <- list()
            for (region in c("top", "rest")) {
                use <- side != 0 & (if (region == "top") top else !top)
                if (paired) {
                    both <- intersect(gene[use & side > 0], gene[use & side < 0])
                    use <- use & gene %in% both
                }
                same <- use & side > 0
                other <- use & side < 0
                n <- uniqueN(gene[use])
                active <- sort(unique(chromosome[use]))
                info <- cbind(labels, ranking = ranking, weight = method, group = region, genes = n,
                    high_sites = sum(same), low_sites = sum(other), chromosomes = length(active))
                key <- paste(ranking, method, region)
                selection[[key]] <- list(label = info, high = sites$row[same], low = sites$row[other])
                if (length(active) < 10L || min(sum(same), sum(other)) < 30L || (paired && n < 30L)) {
                    results[[key]] <- cbind(info, measure = "insufficient")
                    next
                }
                high <- weighted_tail(values, same, gene, chromosome, paired)
                low <- weighted_tail(values, other, gene, chromosome, paired)
                gap <- high - low
                by_group[[region]] <- list(gap = gap, active = active)
                bounds <- apply(gap[c(1L, active + 1L), , drop = FALSE], 2, genomic_interval)
                observed <- data.table(measure = colnames(values), high = high[1, ], low = low[1, ],
                                       gap = bounds[1, ], lo = bounds[2, ], hi = bounds[3, ])
                results[[key]] <- cbind(info, observed)
            }
            if (length(by_group) == 2L) {
                active <- sort(union(by_group$top$active, by_group$rest$active))
                contrast <- by_group$top$gap - by_group$rest$gap
                bounds <- apply(contrast[c(1L, active + 1L), , drop = FALSE], 2, genomic_interval)
                info <- cbind(labels, ranking = ranking, weight = method, group = "top_minus_rest")
                results[[paste(ranking, method, "difference")]] <- cbind(info,
                    data.table(chromosomes = length(active), measure = colnames(values),
                               gap = bounds[1, ], lo = bounds[2, ], hi = bounds[3, ]))
            }
        }
    }
    list(rows = rbindlist(results, fill = TRUE, use.names = TRUE), selections = selection)
}
