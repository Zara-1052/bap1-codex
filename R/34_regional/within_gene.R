# 34_regional/within_gene.R
# Demean each column within gene in the order of the original positions.
gene_center <- function(x,index,n) {
    means <- rowsum(x, index, reorder = TRUE) / n
    x - means[index, , drop = FALSE]
}
# Weighted least squares without an intercept. All values are deviations
# from a gene mean. Use the same relative singular value cutoff as the
# source, number of training rows times machine epsilon here.
gene_prediction <- function(x,y,chrom,weights) {
    residual <- matrix(NA_real_,nrow(y),ncol(y),dimnames = dimnames(y))
    ranks <- list()
    for (ch in sort(unique(chrom))) {
        fit <- chrom != ch
        a <- x[fit, ,drop = FALSE] * sqrt(weights[fit])
        b <- y[fit, ,drop = FALSE] * sqrt(weights[fit])
        values <- svd(a)
        use <- values$d > max(dim(a)) * .Machine$double.eps * max(values$d)
        beta <- values$v[,use,drop = FALSE] %*% (crossprod(values$u[,use,drop = FALSE],b) / values$d[use])
        residual[!fit, ] <- y[!fit, ] - x[!fit, ,drop = FALSE] %*% beta
        ranks[[ch]] <- data.table(held = ch,columns = ncol(a),rank = sum(use),
                                 training = sum(fit),testing = sum(!fit))
    }
    stopifnot(all(is.finite(residual)))
    list(residual = residual, rank = rbindlist(ranks))
}

# Within each chromosome, sum the weighted products and squares.
# A region from a gene with n bins carries weight 1/n. Keep both the
# genome-wide correlation and the distribution of gene covariances.
gene_association <- function(a,b,index,n,chrom,weight,draws) {
    moments <- rowsum(cbind(xy = a*b,xx = a*a,yy = b*b) * weight,chrom,reorder = TRUE)
    stopifnot(identical(as.integer(rownames(moments)),seq_len(ncol(draws))))
    resampled <- draws %*% moments
    rho <- function(x) x[,"xy"] / sqrt(x[,"xx"] * x[,"yy"])
    bounds <- quantile(rho(resampled), c(.025,.975),names = FALSE)
    xy <- sum(moments[,"xy"])
    xx <- sum(moments[,"xx"])
    yy <- sum(moments[,"yy"])
    covariance <- as.vector(rowsum(a * b,index,reorder = TRUE)) / n
    keep <- n >= 5L & covariance != 0
    row <- data.table(bins = length(a),genes = length(n),r = xy/sqrt(xx*yy),slope = xy/xx,
                chrom_low = bounds[1L],chrom_high = bounds[2L],chrom_positive = sum(moments[,"xy"] > 0),
                positive_gene_covariance = sum(keep & covariance > 0),nonzero_genes_5bins = sum(keep))
    list(estimate = row, covariance = covariance, moments = moments)
}
