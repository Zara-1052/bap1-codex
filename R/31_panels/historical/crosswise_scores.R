# 31_panels/historical/crosswise_scores.R
# Matrix columns are the sets that were permuted. Keep this naming even
# though their labels appear in the output column headed TargetSet.
method_scores <- function(x) {
    options <- c("complete","average","single","ward.D2","median","centroid","mcquitty")
    distance <- stats::dist(x)
    fits <- lapply(options,function(method) stats::hclust(distance,method=method))
    scores <- vapply(fits,function(fit) suppressWarnings(cor(distance,cophenetic(fit))),0)
    best <- if (anyNA(scores)) NA_integer_ else which.max(scores)
    list(method=data.table(method=options,score=scores,chosen=seq_along(options)==best),
         fit=if (is.na(best)) NULL else fits[[best]])
}
matrix_rows <- function(x) {
    values <- matrix(x$normalized,nrow=uniqueN(x$target),ncol=uniqueN(x$source),
           dimnames=list(unique(x$target),unique(x$source)))
    stopifnot(identical(rownames(values)[as.vector(row(values))],x$target),
              identical(colnames(values)[as.vector(col(values))],x$source))
    values[!is.finite(values)] <- 0
    row <- method_scores(values)
    same <- identical(rownames(values),colnames(values))
    column <- if (same) row else method_scores(t(values))
    cluster <- !is.null(row$fit) && !is.null(column$fit)
    if (cluster) {
        values <- values[row$fit$order,column$fit$order,drop=FALSE]
    }
    # The historical fallback leaves the matrix unclustered for export,
    # then orders only plottable dimensions of at least three sets.
    display <- function(m) {
        if (cluster || nrow(m)<3L) return(rownames(m))
        fit <- hclust(dist(m),method="ward.D2")
        fit$labels[fit$order]
    }
    list(values=values,rows=row,columns=column,clustered=cluster,
         corX=cor(values),corY=cor(t(values)),
         axis1=display(values),axis2=display(t(values)))
}
# Clipping belongs to the displayed log ratio. Retain actual hit counts.
overlap_ratio <- function(observed,expected) {
    ifelse(observed==0,-10,ifelse(expected>0,pmin(10,pmax(-10,log2(observed/expected))),NA_real_))
}
# Base-pair definitions use reduced regions. For each pair intersect
# the union of A with the union of B after both were clipped to the
# same universe. An individual position cannot contribute twice.
base_pair_grid <- function(a,b,space,denominator=NULL) {
    clip <- function(x) GenomicRanges::intersect(as_ranges(x),space)
    x <- lapply(a,clip)
    y <- lapply(b,clip)
    wide <- function(g) sum(as.numeric(width(g)))
    a_sizes <- vapply(x,wide,0)
    b_sizes <- vapply(y,wide,0)
    total <- if (is.null(denominator)) wide(space) else denominator
    left <- unlist(GenomicRanges::GRangesList(x),use.names=FALSE)
    right <- unlist(GenomicRanges::GRangesList(y),use.names=FALSE)
    hits <- findOverlaps(left,right)
    i <- queryHits(hits)
    j <- subjectHits(hits)
    overlap <- pmin(end(left)[i],end(right)[j])-pmax(start(left)[i],start(right)[j])+1L
    cells <- data.table(source=rep(names(x),lengths(x))[i],target=rep(names(y),lengths(y))[j],width=overlap)
    sums <- cells[,.(overlap_bp=sum(as.numeric(width))),by=.(source,target)]
    d <- CJ(source=names(a),target=names(b))
    d[, overlap_bp := sums[d,on=.(source,target),overlap_bp]]
    d[is.na(overlap_bp),overlap_bp:=0]
    d[, `:=`(universe_bp=total,left_bp=a_sizes[source],right_bp=b_sizes[target])]
    d[, expected_bp := left_bp*right_bp/total]
    d[, log2FE := overlap_ratio(overlap_bp,expected_bp)]
    d[, log2OR := pmax(-10,pmin(10,log2((overlap_bp+.5)*(total-left_bp-right_bp+overlap_bp+.5)/
                                  ((left_bp-overlap_bp+.5)*(right_bp-overlap_bp+.5)))))]
    d[, jaccard := overlap_bp/(left_bp+right_bp-overlap_bp)]
    d
}
