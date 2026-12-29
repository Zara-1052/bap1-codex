# 39_trans/saddle_pixels.R
# Source matrices have 42 population bins. The two extra labels contain
# values outside the 2.5–97.5% range. Keep missing marks separately.
regimes <- c("trans","longcis","shortcis")
membership <- function(data,name) {
    row <- samples[id==name]
    tracks <- if (row$group=="ctrl") "ctrl" else c("ctrl","mut")
    keys <- as.vector(outer(marks,tracks,paste,sep="_"))
    labels <- setNames(data$labels[paste(row$age,keys,sep="_")],keys)
    stopifnot(all(lengths(labels)==nrow(data$positions)))
    labels
}
positions_for_mark <- function(mark,partition,group) {
    paste(mark,if (partition=="own") group else "ctrl",sep="_")
}

# The full map uses missing, bottom-tail, 40 quantiles and upper-tail
# codes. Separate the line-artifact mask and the subsequent wider
# chromosome 8 exclusion without changing the underlying percentiles.
full_address <- function(left,right,regime,mask) {
    left+2L + 43L*(right+1L)+43L^2*(regime-1L+3L*mask)
}

# For a pair, return a corner and its two 20 Mb segments. The first
# two cells are high-high and high-low in the four-quantile corners.
# Cells three and four add the wider-only contributions. Reversing a
# symmetric contact will be done once, after accumulating the counts.
corner_address <- function(left,right) {
    high_left <- left>=33L & left<=40L
    high_right <- right>=33L & right<=40L
    other_left <- left>=1L & left<=8L
    other_right <- right>=1L & right<=8L
    hh <- high_left & high_right
    hl <- (high_left & other_right) | (other_left & high_right)
    index <- which(hh | hl)
    inside <- (left[index]<=4L | left[index]>=37L) & (right[index]<=4L | right[index]>=37L)
    list(index=index,class=1L+as.integer(hl[index])+2L*as.integer(!inside))
}
segment_contributions <- function(i,j,regime,mask,labels,values,raw,segment,n_blocks) {
    status <- corner_address(labels[i],labels[j])
    k <- status$index
    # For the source's unsmoothed long-cis sensitivity keep all
    # unmasked-label corner values, before excluding line artifacts.
    far <- regime[k]==2L
    unsmoothed <- weighted_counts(status$class[far],raw[k[far]],4L)
    selected <- which(mask[k]!=2L)
    l <- k[selected]
    region <- segment[i[l]] + n_blocks*(segment[j[l]]-1L)
    cell <- status$class[selected]-1L+4L*(regime[l]-1L)
    index <- as.integer(region+n_blocks^2*cell)
    # Aggregate only occupied positions. Multiple pixels can have
    # different expected values even within the same segment pair.
    sums <- rowsum(values[l],index,reorder=FALSE)
    list(index=as.integer(rownames(sums)),values=sums[,1L],raw=unsmoothed)
}
