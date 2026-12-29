# 34_regional/paired_covariance.R
# Removing chromatin covariates and correcting for finite RNA precision
# are distinct operations. The latter assumes independent errors between
# animal pairs and a shared signal across pairs. This is a sensitivity test.
source("34_regional/rna_inputs.R")
pair_terms <- list(local_level = 1:2,local_shift = 3L,local = 1:4,
        spatial_level = c(1L,2L,5L,6L,9L,10L),spatial_shift = c(3L,7L,11L),
        spatial_linear = c(1L,3L,5L,7L,9L,11L),spatial = 1:12)
association_pairs <- data.table(predictor = c("PC1","ub"),feature = c(pc_change,ub_change),
                                 outcome = c("fraction","total"))
# Arrange all 12 terms of pair 1, then all terms of pair 2 and so on.
# The first three columns remain the predictor and the two DNA outcomes.
projection_input <- function(d,rna,feature) {
    terms <- setdiff(c(structural,pc_change),feature)
    x <- as.matrix(d[, ..terms])
    x <- sweep(x,2L,colMeans(x))
    x <- sweep(x,2L,sqrt(colMeans(x^2)),"/")
    base <- cbind(intercept = 1,x)
    blocks <- matrix(aperm(rna,c(1L,3L,2L)),nrow = nrow(d))
    y <- cbind(predictor = d[[feature]],fraction = d$adult_fraction_response,
               total = d$adult_total_response,blocks)
    stopifnot(all(is.finite(base)),all(is.finite(y)))
    list(design = base, values = y)
}
# Compute residual covariance from a single crossproduct, divided by
# the number of bins. An explicit least squares fit checks this shortcut.
projected_moments <- function(design, values) {
    products <- crossprod(cbind(design,values))
    i <- seq_len(ncol(design))
    j <- ncol(design) + seq_len(ncol(values))
    g <- products[i,i]
    z <- products[i,j]
    (products[j,j] - crossprod(z,solve(g,z))) / nrow(design)
}

# A partial correlation exists only for a valid covariance matrix.
# Check the variances before attempting to divide by their square roots.
partial_covariance <- function(xy, shared, rna, name) {
    block <- rbind(cbind(xy,shared),cbind(t(shared),rna))
    stopifnot(all(is.finite(block)))
    result <- data.table(RNA = name,min_eigen = NA_real_,variance_x = NA_real_,
                         variance_y = NA_real_,covariance = NA_real_,partial_r = NA_real_,slope = NA_real_,
                         reason = "nonpositive variance")
    if (min(diag(block)) <= 0) return(result)
    sd <- sqrt(diag(block))
    correlation <- block / outer(sd,sd)
    lambda <- min(eigen(correlation,symmetric = TRUE,only.values = TRUE)$values)
    result[, min_eigen := lambda]
    if (lambda <= 0) {
        result[, reason := "nonpositive eigenvalue"]
        return(result)
    }
    remainder <- xy - shared %*% solve(rna,t(shared))
    result[, c("variance_x","variance_y","covariance","partial_r","slope","reason") :=
             .(remainder[1,1],remainder[2,2],remainder[1,2],
               remainder[1,2]/sqrt(prod(diag(remainder))),remainder[1,2]/remainder[1,1],"valid")]
    result
}

# Retain only specified pair-by-term observations. Sign exchanges affect
# the change and change × level, never the level or its square.
condition_on_rna <- function(moments, outcome, terms, pairs = 1:7, signs = rep(1,7L)) {
    m <- length(pairs)
    k <- length(terms)
    slots <- rep(terms,m)
    sample <- rep(pairs,each = k)
    y <- if (outcome == "fraction") 2L else 3L
    ids <- c(1L,y,3L + (sample - 1L) * 12L + slots)
    orientation <- c(1,1,ifelse((slots - 1L) %% 4L >= 2L,signs[sample],1))
    a <- moments[ids,ids] * outer(orientation,orientation)
    r <- a[-(1:2),-(1:2),drop = FALSE]
    # Collapse matching terms across pairs. The ordinary variance of
    # the mean uses all m² products. Removing m diagonal blocks leaves
    # m(m−1) products between different pairs.
    incidence <- diag(k)[rep(seq_len(k),m), ,drop = FALSE]
    cross <- a[1:2,-(1:2),drop = FALSE] %*% incidence / m
    pooled <- crossprod(incidence,r %*% incidence)
    same_pair <- matrix(0,k,k)
    for (i in seq_len(m)) {
        block <- (i - 1L) * k + seq_len(k)
        same_pair <- same_pair + r[block,block,drop = FALSE]
    }
    measured <- pooled / (m*m)
    distinct <- (pooled - same_pair) / (m*(m-1L))
    stopifnot(max(abs(distinct - t(distinct))) < 1e-8)
    rbind(partial_covariance(a[1:2,1:2],cross,measured,"measured"),
          partial_covariance(a[1:2,1:2],cross,distinct,"cross_pair"))
}
unadjusted_pair <- function(moments,outcome) {
    keep <- if (outcome == "fraction") c(1L,2L) else c(1L,3L)
    a <- moments[keep,keep]
    data.table(RNA = "before_RNA",min_eigen = NA_real_,variance_x = a[1,1],variance_y = a[2,2],
        covariance = a[1,2],partial_r = a[1,2]/sqrt(prod(diag(a))),slope = a[1,2]/a[1,1],reason = "valid")
}
# Apply all seven RNA definitions to one genomic sample or one pair
# omission. Keep the no-RNA estimate beside every adjusted estimate.
precision_panel <- function(gram,outcome,keep,omission) {
    rows <- list(none = unadjusted_pair(gram,outcome))
    for (name in names(pair_terms)) rows[[name]] <- condition_on_rna(gram,outcome,pair_terms[[name]],keep)
    cbind(omit = omission,rbindlist(rows,idcol = "design"))
}
