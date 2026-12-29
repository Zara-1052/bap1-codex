# 39_trans/diagonal_expectations.R
# Count observed read opportunities, including the valid pixel pairs
# without a stored count. Cross-correlation uses zero padding, so the
# last genomic position is never paired with the first at a short lag.
lag_counts <- function(left,right=left) {
    n <- length(left)
    size <- 2^ceiling(log2(2*n-1))
    a <- fft(c(as.numeric(left),numeric(size-n)))
    b <- if (identical(left,right)) a else fft(c(as.numeric(right),numeric(size-n)))
    raw <- Re(fft(Conj(a)*b,inverse=TRUE)[seq_len(n)])/size
    stopifnot(max(abs(raw-round(raw)))<1e-6)
    round(raw)
}

# Smooth each sum and its denominator separately over log10 separation.
# The cooltools grid retains at most ten evaluation points per kernel
# standard deviation. Use log-log interpolation between retained points.
smooth_diagonal <- function(total,possible,sigma=.1,window=5,per_sigma=10L,keep_ignored_counts=FALSE) {
    d <- seq_along(total)-1L
    n <- length(d)
    y <- cbind(total,possible)
    y[1:2,1L] <- 0
    if (!keep_ignored_counts) y[1:2,2L] <- 0
    locations <- 1L
    ratio <- 10^(sigma/per_sigma)
    current <- 1L
    for (k in 2:n) {
        if (d[k] > d[current]*ratio) {
            locations <- c(locations,k)
            current <- k
        }
    }
    if (current != n) locations <- c(locations,n)
    log_distance <- log10(d)
    result <- matrix(0,length(locations),2L)
    for (j in 2:length(locations)) {
        center <- log_distance[locations[j]]
        low <- findInterval(center-sigma*window,log_distance,left.open=TRUE)+1L
        high <- findInterval(center+sigma*window,log_distance,left.open=TRUE)
        use <- low:high
        w <- exp(-((center-log_distance[use])^2)/2/sigma/sigma)
        w <- w/sum(w)
        result[j,1L] <- sum(y[use,1L]*w)
        result[j,2L] <- sum(y[use,2L]*w)
    }
    interpolate <- function(z) {
        stopifnot(all(z[-1L]>0))
        c(0,exp(approx(log(d[locations[-1L]]),log(z[-1L]),log(d[-1L]))$y))
    }
    smoothed_contacts <- interpolate(result[,1L])
    smoothed_pixels <- interpolate(result[,2L])
    data.table(lag=d,total,possible,raw=y[,1L]/y[,2L],
        fitted=seq_len(n)%in%locations,smoothed_contacts,smoothed_pixels,
        smoothed=smoothed_contacts/smoothed_pixels)
}

# Return separate denominators for every chromosome pair or diagonal.
# External masks restrict later labels. They do not change the ICE or
# the expected counts in either of the two historical calculations.
map_expectations <- function(path,b,include_cis=TRUE) {
    file <- open_cooler(path)
    on.exit(file$close())
    chunks <- map_chunks(file)
    nv <- tabulate(b$chromosome[b$valid],19L)
    total <- numeric(19L^2)
    width <- max(tabulate(b$chromosome,19L))
    same <- numeric(19L*width)
    for (k in seq_len(nrow(chunks))) {
        p <- pixel_chunk(file,chunks[k])
        use <- b$valid[p$i] & b$valid[p$j]
        i <- p$i[use]
        j <- p$j[use]
        value <- p$count[use]*b$weight[i]*b$weight[j]
        a <- b$chromosome[i]
        z <- b$chromosome[j]
        tr <- a!=z
        cell <- (a[tr]-1L)*19L + z[tr]
        total <- total + weighted_counts(cell,value[tr],length(total))
        if (include_cis) {
            class <- (a[!tr]-1L)*width+(j[!tr]-i[!tr])+1L
            same <- same + weighted_counts(class,value[!tr],length(same))
        }
        if (k%%50L==0L) cat(basename(path),"expectations through",k,"of",nrow(chunks),"blocks\n")
    }
    between <- matrix(total,nrow=19L,byrow=TRUE)
    expected <- (between+t(between))/outer(nv,nv)
    colnames(expected) <- rownames(expected) <- autosomes
    cis <- list()
    if (include_cis) for (k in 1:19) {
        good <- b[chrom==autosomes[k],valid]
        possible <- lag_counts(good)
        stopifnot(possible[1L]==sum(good),sum(possible)==sum(good)*(sum(good)+1)/2)
        sums <- same[(k-1L)*width+seq_along(good)]
        cis[[autosomes[k]]] <- smooth_diagonal(sums,possible)
    }
    list(trans=expected,balanced=between+t(between),valid=nv,cis=cis)
}
