# 32_promoters/section_32d_marginals.R
# Do the stored cis factors divide or multiply raw Hi-C counts?
# Unit  marginal cis coverage of a valid 5 kb bin within one library and chromosome
# Inputs  32a weights and original twelve maps
# Output  tables/ice_marginals.tsv
# Working directory  research/R. Rscript 32_promoters/section_32d_marginals.R

source("32_promoters/cooler.R")
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
folder <- "32_promoters/tables"
sources <- fread(file.path(folder, "cooler_sources.tsv"))
check_chromosomes <- c("chr10", "chr1", "chr19")
bin_bp <- 5000L

# 32d.1  Compare raw marginals with both directions of weighting -------------
# Evaluate all cis distances except the first two diagonals neglected by
# ICE. These checks cannot be made on the short band alone.
marginal_variation <- function(path, native, chromosome) {
    map <- open_cooler(path)
    on.exit(map$close())
    index <- cooler_index(map, bin_bp)
    k <- match(chromosome, index$chromosomes)
    from <- index$offsets[k]
    to <- index$offsets[k + 1L]
    w <- native[(from + 1L):to]
    valid <- is.finite(w) & w > 0
    coverage <- matrix(0, nrow = length(w), ncol = 3L, dimnames = list(NULL, c("raw", "divided", "multiplied")))
    for (lo in seq(from, to - 1L, by = 2048L)) {
        pixels <- read_pixels(map, index, lo, min(lo + 2048L, to))
        cis <- pixels$b < to & pixels$b - pixels$a >= 2L
        a <- pixels$a[cis] - from + 1L
        b <- pixels$b[cis] - from + 1L
        use <- valid[a] & valid[b]
        a <- a[use]
        b <- b[use]
        count <- pixels$n[cis][use]
        if (!length(count)) next
        product <- w[a] * w[b]
        values <- cbind(count, count / product, count * product)
        for (endpoint in list(a, b)) {
            totals <- rowsum(values, endpoint, reorder = FALSE)
            bins <- as.integer(rownames(totals))
            coverage[bins, ] <- coverage[bins, , drop = FALSE] + totals
        }
    }
    # Match population standard deviation, with the denominator n.
    x <- coverage[valid, , drop = FALSE]
    cv <- sqrt(colMeans(sweep(x, 2, colMeans(x), "-")^2)) / colMeans(x)
    data.table(chrom = chromosome, n_valid = sum(valid), n = length(valid),
               raw_cv = cv[1], divided_cv = cv[2], multiplied_cv = cv[3])
}

# 32d.2  Preserve the individual chromosomes, without pooling ---------------
marginals <- list()
for (i in seq_len(nrow(sources))) {
    source_row <- sources[i]
    prefix <- paste(source_row$age, source_row$sample, sep = "_")
    w <- readRDS(file.path(folder, "ice", paste0(prefix, "_ice.rds")))
    for (ch in check_chromosomes) {
        d <- marginal_variation(source_row$path, w, ch)
        print(d)
        if (!(d$divided_cv < .01 && d$multiplied_cv > d$raw_cv && d$raw_cv > .1)) {
            stop("Unexpected convention for ", prefix, " on ", ch)
        }
        marginals[[paste(prefix, ch)]] <- cbind(source_row[, .(age, sample)], d)
    }
}
checks <- rbindlist(marginals)
print(checks[, .(mean_raw = mean(raw_cv), largest_after_dividing = max(divided_cv)), by = age])
fwrite(checks, file.path(folder, "ice_marginals.tsv"), sep = "\t")
cat("Saved separate marginal checks for every sample in", folder, "\n")
