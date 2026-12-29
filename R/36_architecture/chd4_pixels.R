# 36_architecture/chd4_pixels.R
# Optional native path for complete local P22 .hic files. The original
# extraction queried online blocks without storing these entire maps.
# The current rerun starts with their retained chromosome-pair blocks.
source("36_architecture/megabases.R")
hic_header <- function(path, grid) {
    header <- strawr::readHicChroms(path)
    resolutions <- strawr::readHicBpResolutions(path)
    rows <- grid[center == 0L & aut == TRUE]
    length <- header$length[match(sub("^chr", "", rows$chrom), header$name)]
    stopifnot(all(length == rows$bases), all(c(500000L,1000000L) %in% resolutions))
    data.table(file = basename(path), chromosome = rows$chrom, bases = length,
               resolutions = paste(resolutions, collapse = ","))
}

# Request unnormalized contacts and keep one cis triangle. Validate both
# axes even when the two chromosomes differ. Do not add a second diagonal.
hic_pixels <- function(path, ch1, ch2, resolution, grid) {
    raw <- strawr::straw("NONE", path, sub("^chr","",ch1), sub("^chr","",ch2), "BP", resolution,
                         matrix = "observed")
    result <- data.table(x = raw[[1L]], y = raw[[2L]], count = raw[[3L]])
    stopifnot(nrow(result) > 0L, all(result$x %% resolution == 0), all(result$y %% resolution == 0),
        min(result$x) >= 0, min(result$y) >= 0, max(result$x) < grid[chrom == ch1, bases[1L]],
        max(result$y) < grid[chrom == ch2, bases[1L]], min(result$count) > 0,
        all(result$count == as.integer(result$count)))
    if (ch1 == ch2) stopifnot(all(result$x <= result$y))
    result
}
centered_block <- function(pixels, ch1, ch2, grid) {
    a <- megabase_index(rep(ch1, nrow(pixels)), pixels$x, grid)
    b <- megabase_index(rep(ch2, nrow(pixels)), pixels$y, grid)
    stopifnot(all(a <= b))
    ids <- contact_cell(a, b) - 1L
    grouped <- rowsum(pixels$count, ids, reorder = TRUE)
    list(keys = as.integer(rownames(grouped)), counts = as.integer(grouped[, 1L]))
}
native_block <- function(path, ch1, ch2, grid, verify) {
    half <- hic_pixels(path, ch1, ch2, 500000L, grid)
    block <- centered_block(half, ch1, ch2, grid)
    block$audit <- NA_real_
    if (verify) {
        # The second resolution uses edge-aligned megabases. Compare at
        # those coordinates before centering the 500 kb measurements.
        whole <- hic_pixels(path, ch1, ch2, 1000000L, grid)
        conventional <- function(x) x[, .(n = sum(count)), keyby = .(a = x %/% 1000000L, b = y %/% 1000000L)]
        stopifnot(isTRUE(all.equal(conventional(half), conventional(whole), tolerance = 0)))
        block$audit <- sum(whole$count)
    }
    block
}
