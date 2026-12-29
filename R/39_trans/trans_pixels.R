# 39_trans/trans_pixels.R
# Fetch specified full-depth pixels from a sparse upper triangle.
# Keys are zero-based indices. Every missing sparse entry is a measured
# zero until a validity or chromosome-boundary rule excludes that cell.
pixel_counts <- function(file, lower, upper, index) {
    stopifnot(length(lower)==length(upper), all(lower<upper), all(lower>=0L))
    n <- length(index$first_pixel)-1L
    key <- lower*n + upper
    left <- sort(unique(lower))
    blocks <- split(left,cumsum(c(TRUE,diff(left)>8L) | seq_along(left) %% 60L == 0L))
    result <- integer(length(key))
    visited <- logical(length(key))
    for (rows in blocks) {
        i <- which(lower >= rows[1L] & lower <= tail(rows,1L))
        begin <- index$first_pixel[rows[1L]+1L]
        end <- index$first_pixel[tail(rows,1L)+2L]
        ids <- as.integer(cooler_values(file[["pixels/bin2_id"]],begin,end))
        sizes <- diff(index$first_pixel[(rows[1L]+1L):(tail(rows,1L)+2L)])
        offsets <- rep.int(rows[1L]:tail(rows,1L),sizes)
        stored <- offsets*n+ids
        counts <- as.integer(cooler_values(file[["pixels/count"]],begin,end))
        m <- match(key[i],stored)
        ok <- !is.na(m)
        result[i[ok]] <- counts[m[ok]]
        visited[i] <- TRUE
    }
    stopifnot(all(visited))
    result
}
# Either orientation identifies one physical pixel. The original comparison
# orders pair names alphabetically, independently of the Cooler header.
canonical_positions <- function(b, left, right) {
    a <- left+1L
    z <- right+1L
    flip <- b$chrom[a]>b$chrom[z]
    i <- ifelse(flip,z,a)
    j <- ifelse(flip,a,z)
    data.table(c1=b$chrom[i],b1=b$bin[i],c2=b$chrom[j],b2=b$bin[j],
               first=as.integer(i-1L),second=as.integer(j-1L))
}
# Double precision, as in a 3 by 3 array's pairwise reduction. Absence
# of a valid bin differs from a valid zero-contact pair.
mean_neighborhood <- function(x) {
    stopifnot(ncol(x)==9L)
    n <- rowSums(is.finite(x))
    x[!is.finite(x)] <- 0
    total <- ((x[,1]+x[,2])+(x[,3]+x[,4]))+((x[,5]+x[,6])+(x[,7]+x[,8]))+x[,9]
    total/n
}
