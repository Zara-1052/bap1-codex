# 34_regional/pilot_pairs.R
# Pair animals within assay. The four contrasts share mice and cannot
# serve as independent observations for an uncertainty estimate.
source("66_noncg/pilot_sites.R")
paired_controls <- c(1L, 1L, 2L, 2L)
paired_mutants <- c(3L, 4L, 3L, 4L)
pair_names <- paste(pilot_mice[paired_controls], pilot_mice[paired_mutants], sep = "-")
# Zero-based context codes in 66d. Reverse-strand cytosines have
# already been oriented on the cytosine strand.
pilot_contexts <- list(CA = 0:3, CAC = 1L, CC = 4:7, CT = 12:15,
                       CTC = 13L, CAA = 0L, CAG = 2L, CAT = 3L)
stopifnot(identical(context_labels[pilot_contexts$CA + 1L], c("CAA","CAC","CAG","CAT")))

# Sum values by integer index. Leave empty groups at zero until dividing
# by the number of observed sites (empty means are then missing).
sum_by_index <- function(value, index, n) {
    total <- numeric(n)
    if (length(index)) {
        groups <- rowsum(value, index, reorder = FALSE)
        total[as.integer(rownames(groups))] <- groups[, 1L]
    }
    total
}
per_site <- function(total, n) {
    n[n == 0] <- NA_integer_
    100 * total / n
}

# 34n.1  How often can WGBS and evoC interrogate the same CpG? ------------
# Match at the reference C. WGBS sums the two strands of the dyad.
# Keep CpGs with both evoC rates measured in every library of both ages.
pilot_cpg <- function(ch, bins) {
    pilot <- readRDS(file.path("01_measurements/wgbs", paste0(ch, ".rds")))
    evo <- read_sites(ch)
    stopifnot(all(pilot$pos == evo$pos), identical(dimnames(pilot$counts)[[2L]], pilot_mice))
    dna <- evo$milli[, 9:16, , drop = FALSE]
    stopifnot(all(startsWith(dimnames(dna)[[2L]][1:4], "evoC-Bap1-ctrl")),
              all(startsWith(dimnames(dna)[[2L]][5:8], "evoC-Bap1-mut")))
    classified <- dna[, , "mc"] + dna[, , "hmc"]
    shift <- (rowMeans(classified[, 5:8]) - rowMeans(classified[, 1:4])) / 1000
    depth <- pilot$counts[, , "m"] + pilot$counts[, , "u"]
    valid <- depth >= 1 & depth <= 20
    fraction <- pilot$counts[, , "m"] / depth
    fraction[!valid] <- NA_real_
    result <- list()
    # In a pair both libraries must cover the site. In the pooled group
    # average fractions across the available mice within each genotype.
    left <- rowMeans(fraction[, 1:2], na.rm = TRUE)
    right <- rowMeans(fraction[, 3:4], na.rm = TRUE)
    for (label in c(pair_names, "pool", "common")) {
        if (label %in% pair_names) {
            k <- match(label, pair_names)
            delta <- fraction[, paired_mutants[k]] - fraction[, paired_controls[k]]
        } else {
            delta <- right - left
            if (label == "common") delta[rowSums(valid) < 4L] <- NA_real_
        }
        measured <- evo$common & is.finite(delta)
        index <- evo$pos[measured] %/% 25000L + 1L
        count <- tabulate(index, nbins = bins)
        result[[paste0("wgc_n_", label)]] <- count
        result[[paste0("wgc_delta_", label)]] <- per_site(sum_by_index(delta[measured], index, bins), count)
        result[[paste0("evc_delta_", label)]] <- per_site(sum_by_index(shift[measured], index, bins), count)
    }
    as.data.table(result)
}

# 34n.2  Which changes are specific to non-CG contexts? -------------------
# Match cytosines by the original coordinate within a chromosome and
# assay. A non-CG cytosine has no partner strand to pool into a dyad.
match_pilot <- function(control, mutant, bins, inspect = FALSE) {
    j <- findInterval(control$p, mutant$p)
    use <- j > 0L & control$c < 16L & mutant$p[pmax(j, 1L)] == control$p
    match_id <- j[use]
    code <- control$c[use]
    stopifnot(all(code == mutant$c[match_id]))
    # Both operands were float32. Subtraction preceded the conversion
    # to double for summing. A value of zero can be a measured fraction.
    change <- float32(mutant$v[match_id] - control$v[use])
    index <- (control$p[use] %/% 25000L) * 16L + code + 1L
    count <- matrix(tabulate(index, bins * 16L), ncol = 16L, byrow = TRUE)
    total <- matrix(sum_by_index(change, index, bins * 16L), ncol = 16L, byrow = TRUE)
    results <- list()
    for (label in names(pilot_contexts)) {
        columns <- pilot_contexts[[label]] + 1L
        n <- rowSums(count[, columns, drop = FALSE])
        effect <- per_site(rowSums(total[, columns, drop = FALSE]), n)
        results[[paste0(label, "_n")]] <- n
        results[[paste0(label, "_delta")]] <- effect
    }
    if (inspect) {
        # Direct set intersection supplies a check on the sorted lookup.
        common <- intersect(control$p, mutant$p)
        a <- match(common, control$p)
        b <- match(common, mutant$p)
        for (label in c("CAC","CA","CC")) {
            keep <- control$c[a] %in% pilot_contexts[[label]]
            direct <- float32(mutant$v[b[keep]] - control$v[a[keep]])
            n <- results[[paste0(label, "_n")]]
            y <- results[[paste0(label, "_delta")]]
            stopifnot(sum(n) == sum(keep), abs(sum(y * n, na.rm = TRUE) / sum(n) - 100 * mean(direct)) < 1e-7)
        }
    }
    as.data.table(results)
}
