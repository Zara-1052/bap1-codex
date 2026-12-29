# 35_partners/partner_covariance.R
# A preferred partner with a narrower distribution might win an
# absolute-error comparison without covarying more strongly. Compare
# covariances separately on a common scale.
source("35_partners/equal_distances.R")

# Each of the eligible anchors carries equal mass. The two columns are
# independent measurement groups. Reverse the order at both flanks to
# avoid a within-library comparison. Center each direction separately
# within chromosome before pooling covariance and variance estimates.
partner_moments <- function(values,pairs) {
    visits <- tabulate(pairs$center,nbins = nrow(values))
    anchors <- sum(visits > 0L)
    weight <- 1 / visits[pairs$center] / anchors
    stopifnot(abs(sum(weight) - 1) < 1e-12)
    x <- values[pairs$center, ,drop = FALSE]
    y <- values[pairs$preferred,2:1,drop = FALSE]
    z <- values[pairs$other,2:1,drop = FALSE]
    loss <- abs(x - z) - abs(x - y)
    win <- sum((.5 + .5*sign(loss)) * weight) / 2
    difference <- sum(loss * weight) / 2
    center <- function(v) sweep(v,2L,colSums(v * weight))
    x <- center(x)
    y <- center(y)
    z <- center(z)
    moment <- function(value) sum(value * weight) / 2
    data.table(triples = nrow(pairs),anchors,win,mae_saved = difference,
        var_center = moment(x*x),var_preferred = moment(y*y),var_other = moment(z*z),
        cov_preferred = moment(x*y),cov_other = moment(x*z))
}

# Rows of x are observed or resampled chromosome averages. Give both
# covariances the same denominator, and preserve ordinary correlations
# and the ratio of marginal standard deviations beside that comparison.
standardize_moments <- function(x) {
    common <- sqrt(x[,"var_center"] * (x[,"var_preferred"] + x[,"var_other"]) / 2)
    stopifnot(all(common > 0))
    cbind(scaled_preferred = x[,"cov_preferred"]/common,
          scaled_other = x[,"cov_other"]/common,
          scaled_gain = (x[,"cov_preferred"] - x[,"cov_other"])/common,
          r_preferred = x[,"cov_preferred"] / sqrt(x[,"var_center"] * x[,"var_preferred"]),
          r_other = x[,"cov_other"] / sqrt(x[,"var_center"] * x[,"var_other"]),
          relative_sd = sqrt(x[,"var_preferred"]/x[,"var_other"]))
}

# Draw a new set of chromosome multiplicities for each ordered test.
# A chromosome with more eligible anchors contributes more to the
# point estimate and each bootstrap replicate in which it is drawn.
aggregate_moments <- function(rows,rng,n_draws,np) {
    stopifnot(nrow(rows) == 19L,uniqueN(rows$chrom) == 19L,all(rows$anchors > 0))
    fields <- c("win","mae_saved","var_center","var_preferred","var_other","cov_preferred","cov_other")
    values <- as.matrix(rows[, ..fields])
    draws <- array_from_file(rng$multinomial(19L,np$array(rep(1/19,19L)),size = as.integer(n_draws)))
    weights <- sweep(rbind(rep(1,19L),draws),2L,rows$anchors,"*")
    raw <- (weights %*% values) / rowSums(weights)
    measures <- standardize_moments(raw)
    limits <- quantile(measures[-1L,"scaled_gain"],c(.025,.975),names = FALSE)
    wins <- quantile(raw[-1L,"win"],c(.025,.975),names = FALSE)
    result <- data.table(chromosomes = nrow(rows),triples = sum(rows$triples),anchors = sum(rows$anchors),
                         as.data.table(raw[1L, ,drop = FALSE]),as.data.table(measures[1L, ,drop = FALSE]),
                         gain_low = limits[1],gain_high = limits[2],win_low = wins[1],win_high = wins[2],
                         chrom_positive = sum(rows$cov_preferred > rows$cov_other))
    colnames(draws) <- rows$chrom
    list(result = result,draws = draws)
}
