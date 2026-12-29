# 39_trans/significance.R
# FitHiC2's upper binomial tail P[X >= count]. The original distribution
# routine is SciPy's bdtrc. Keep the count minus one and both parameters
# visible in R. pbinom supplies an independent tail where precision allows.
special <- reticulate::import("scipy.special",convert = FALSE)
contact_tail <- function(count, depth, probability) {
    if (!length(count)) return(numeric())
    stopifnot(all(count >= 1L),all(probability >= 0 & probability <= 1),
              length(probability)==1L || length(probability) == length(count))
    k <- reticulate::np_array(as.numeric(count)-1)
    pr <- reticulate::np_array(as.numeric(probability))
    as.numeric(array_from_file(special$bdtrc(k,as.numeric(depth),pr)))
}
printed_tail <- function(p) as.numeric(sprintf("%.6e",p))
printed_expected <- function(x) as.numeric(sprintf("%.6f",x))

# The installed algorithm uses ascending cumulative maxima of p*N/rank.
# The first member of a tie has its largest candidate, so all equal
# values share that member's result. Use exact matches, including very
# small p-values from the final bins. Exclude missing probabilities.
grouped_adjustment <- function(p,frequency,tests,offset = 0) {
    finite <- is.finite(p) & frequency>0
    x <- p[finite]
    n <- frequency[finite]
    order <- order(x,method = "radix")
    sorted <- x[order]
    multiplicity <- n[order]
    ranks <- c(1,1+head(cumsum(as.numeric(multiplicity)),-1L))
    candidate <- pmin(1,sorted*tests/(ranks+offset))
    candidate[sorted == 1] <- 1
    q <- rep(NA_real_,length(p))
    q[which(finite)[order]] <- cummax(candidate)
    q
}

# Reach each retained 100 kb pair again by both the native bin IDs
# and the positions printed in the FitHiC significance file.
candidate_pixels <- function(data) {
    d <- copy(data$pixels)
    b <- data$bins
    left <- d$bin1+1L
    right <- d$bin2+1L
    d[, `:=`(chr1 = b$chrom[left], mid1 = b$mid[left], chr2 = b$chrom[right],mid2 = b$mid[right])]
    d
}
