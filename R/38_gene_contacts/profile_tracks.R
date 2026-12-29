# 38_gene_contacts/profile_tracks.R
# Read the stored BigWig runs at base resolution. Require continuous support
# on the entire autosome. Split a run at every 5 kb boundary it crosses.
# Sum value × bases in each complete bin and divide by its width.
mean_track <- function(path, ch, starts, chromosome_bp, bin_bp = 5000L) {
    x <- read_bigwig(path, ch)
    stopifnot(attr(x, "chrom_length") == chromosome_bp, x$start[1] == 0L,
              tail(x$end, 1L) == chromosome_bp, all(head(x$end, -1L) == tail(x$start, -1L)),
              all(is.finite(x$value)), all(x$value >= 0), all(starts %% bin_bp == 0L),
              all(starts >= 0L), all(starts + bin_bp <= chromosome_bp))
    boundaries <- seq.int(0L, chromosome_bp - 1L, by = bin_bp)
    cuts <- sort(unique(c(x$start, boundaries)), method = "radix")
    widths <- diff(c(cuts, chromosome_bp))
    intensity <- x$value[findInterval(cuts, x$start)]
    total <- rowsum(intensity * widths, cuts %/% bin_bp, reorder = FALSE)
    total[starts %/% bin_bp + 1L, 1L] / bin_bp
}

# At regularly spaced positions ask the decoder directly for exact means.
# These direct values are independent checks, never substituted into the bins.
profile_bins <- function(grid, path, sizes, per_chromosome, atol, rtol) {
    bw <- reticulate::import("pyBigWig", convert = FALSE)$open(path)
    on.exit(bw$close())
    values <- rep(NA_real_, nrow(grid))
    checks <- list()
    for (ch in unique(grid$chrom)) {
        i <- which(grid$chrom == ch)
        pos <- grid$start[i]
        values[i] <- mean_track(path, ch, pos, sizes$bp[match(ch, sizes$chrom)])
        take <- i[1L + as.integer(seq(0, length(i) - 1L, length.out = per_chromosome))]
        direct <- vapply(grid$start[take], function(start) {
            reticulate::py_to_r(bw$stats(ch, as.integer(start), as.integer(start + 5000L),
                type = "mean", exact = TRUE))[[1]]
        }, numeric(1))
        checks[[ch]] <- data.table(chrom = ch, start = grid$start[take], per_base = values[take], source_stats = direct)
        mismatch <- checks[[ch]][abs(per_base - source_stats) > atol + rtol * abs(source_stats)]
        if (nrow(mismatch)) { print(mismatch[1]); stop("Disagreement with exact BigWig summary in ", path) }
        cat(basename(path), ch, length(i), "bins\n")
    }
    stopifnot(all(is.finite(values)))
    list(signal = values, checks = rbindlist(checks))
}
source_hash <- function(path) {
    strsplit(system2("sha256sum", shQuote(path), stdout = TRUE), " ")[[1]][1]
}
