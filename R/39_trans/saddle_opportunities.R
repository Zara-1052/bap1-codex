# 39_trans/saddle_opportunities.R
# The denominator counts all valid pairs, even where the sparse Cooler
# contains no row. Use the same chromosome masks as for measured counts.
symmetrize <- function(x) x + aperm(x,c(2L,1L,3L))
select_classes <- function(z,width) {
    list(top=(41L-width):40L+1L,bottom=seq_len(width)+1L)
}

# All separations at least 120 bins are the complement of 0..119.
# At these short separations count directly and retain the two endpoint
# segments for the block omissions. Zero separation contributes only once.
near_opportunities <- function(b,label,n_blocks) {
    n <- nrow(b)
    valid <- b$valid & label>=0L
    mask <- as.integer(b$artifact)+as.integer(b$extended)
    near <- short <- array(0,c(42L,42L,3L))
    block_near <- block_short <- array(0,c(n_blocks,n_blocks,4L))
    for (lag in 0:119) {
        i <- seq_len(n-lag)
        j <- i+lag
        good <- valid[i] & valid[j] & b$chromosome[i]==b$chromosome[j]
        i <- i[good]
        j <- j[good]
        group <- pmax.int(mask[i],mask[j])
        cell <- label[i]+1L+42L*label[j]+42L^2*group
        m <- array(tabulate(cell,42L*42L*3L),dim(near))
        if (lag>0L) m <- symmetrize(m)
        near <- near+m
        if (lag>=3L && lag<40L) short <- short+m

        status <- corner_address(label[i],label[j])
        select <- which(group[status$index]!=2L)
        use <- status$index[select]
        bin <- b$segment[i[use]] + n_blocks*(b$segment[j[use]]-1L)
        address <- bin + n_blocks^2*(status$class[select]-1L)
        m <- array(tabulate(address,n_blocks*n_blocks*4L),dim(block_near))
        if (lag>0L) m <- symmetrize(m)
        block_near <- block_near+m
        if (lag>=3L && lag<40L) block_short <- block_short+m
    }
    list(near=near,short=short,block_near=block_near,block_short=block_short)
}
# Sum over mask categories. Index 1 remains outside the wide exclusion.
# Index 2 enters only under the narrower historical exclusion. Index 3
# consists of the original artifact intervals.
mask_indices <- list(review=1:3,lab=1:2,extended=1L)
collapse_status <- function(array,indices) {
    result <- array[,,indices[1]]
    if (length(indices)>1L) for (i in indices[-1L]) result <- result+array[,,i]
    result
}
full_opportunities <- function(b,label,near,rule) {
    use <- b$valid & label>=0L
    if (rule=="lab") use <- use & !b$artifact
    if (rule=="extended") use <- use & !b$extended
    uid <- b$chromosome[use]+19L*label[use]
    by_chrom <- matrix(tabulate(uid,19L*42L),nrow=19L)
    all <- outer(colSums(by_chrom),colSums(by_chrom))
    same <- crossprod(by_chrom)
    omit <- collapse_status(near$near,mask_indices[[rule]])
    local <- collapse_status(near$short,mask_indices[[rule]])
    stopifnot(all(same>=omit),all(omit>=local))
    list(trans=all-same,longcis=same-omit,shortcis=local)
}
# A segment by segment matrix uses both directions of each pair. The
# high-low count includes low-high. The same factor of two multiplies
# the numerator and denominator of its mean.
segment_opportunities <- function(b,label,near,width,n_blocks) {
    x <- corner_status(label,width)
    x[!b$valid | b$artifact] <- 0L
    high <- as.numeric(tabulate(b$segment[x==1L],n_blocks))
    low <- as.numeric(tabulate(b$segment[x==2L],n_blocks))
    chromosome <- b$chromosome[match(seq_len(n_blocks),b$segment)]
    same <- outer(chromosome,chromosome,"==")
    hh <- outer(high,high)
    mixed <- outer(high,low)+outer(low,high)
    columns <- if (width==4L) 1L else c(1L,3L)
    subset <- function(y,k) collapse_status(y,columns+k)
    list(trans=list(hh=hh*!same,hl=mixed*!same),
         longcis=list(hh=hh*same-subset(near$block_near,0L),
                      hl=mixed*same-subset(near$block_near,1L)),
         shortcis=list(hh=subset(near$block_short,0L),hl=subset(near$block_short,1L)))
}
unsmoothed_counts <- function(b,label,fit,width) {
    status <- corner_status(label,width)
    status[!b$valid] <- 0L
    pairs <- lapply(autosomes,function(chrom) {
        x <- status[b$chrom==chrom]
        d <- fit$cis[[chrom]]
        keep <- d$lag>=120L & is.finite(d$raw) & d$raw>0
        # One high pair occurs once above the diagonal. The high-low
        # comparison includes both possible upstream classes.
        high <- lag_counts(x==1L)
        mixed <- lag_counts(x==1L,x==2L)+lag_counts(x==2L,x==1L)
        data.table(chrom,hh=sum(high[keep]),hl=sum(mixed[keep]))
    })
    rbindlist(pairs)
}
