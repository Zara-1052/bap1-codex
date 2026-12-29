# 39_trans/matched_counts.R
# The matching draw is made on every recorded pixel, even if a coordinate
# fails the quality filter. A map that needs no thinning consumes no draws.
contact_draw <- function(fraction) {
    if (fraction == 1) return(function(count) count)
    stopifnot(fraction > 0, fraction < 1)
    numpy <- reticulate::import("numpy",convert = FALSE)
    random <- numpy$random$default_rng(42L)
    function(count) {
        thinned <- as.integer(array_from_file(random$binomial(numpy$array(count),fraction)))
        stopifnot(length(thinned)==length(count),all(thinned >= 0L),all(thinned <= count))
        thinned
    }
}

# Save one small checksum per block of ordered retained pixel coordinates
# and counts. The significance-file check uses these exact block boundaries.
pixel_signatures <- function(x,y,n) {
    digest::digest(list(as.integer(x),as.integer(y),as.integer(n)),algo = "sha256")
}

# Tabulate the observed cis count at every exact midpoint separation,
# including zero and distances to a shorter final bin.
cis_counts <- function(left, right, count, b) {
    d <- b$mid[right] - b$mid[left]
    g <- sort(unique(d))
    i <- match(d,g)
    data.table(distance = g, pairs = tabulate(i,length(g)),
               contacts = weighted_counts(i,count,length(g)))
}
