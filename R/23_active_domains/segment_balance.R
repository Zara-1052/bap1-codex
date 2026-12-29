# 23_active_domains/segment_balance.R
# Compare class-level shifts after assigning the comparator the same
# distribution of selected control and response features as the focal group.

# Raw moments and, where requested, squares of the raw quantity.
moment_matrix <- function(x, fields=balance_terms, square=squares) {
  design <- as.matrix(x[, ..fields])
  if (length(square)) {
    added <- as.matrix(x[, ..square])^2
    colnames(added) <- paste0(square,"^2")
    design <- cbind(design,added)
  }
  design
}
weighted_moments <- function(x,w) as.vector(crossprod(w,x))/sum(w)

# Entropy balancing starts with mass proportional to segment territory.
# Solve for a tilting parameter that brings all standardized differences
# to zero. The log-sum-exp expression keeps the largest weight finite.
# The original BFGS stopping flag and the attained balance are distinct.
balance_territory <- function(features,base_mass,target) {
  mu <- colMeans(features)
  centered <- sweep(features,2L,mu)
  sd <- sqrt(colMeans(centered^2))
  sd[sd==0] <- 1
  standardized <- sweep(centered,2L,sd,"/")
  gap <- sweep(standardized,2L,(target-mu)/sd)
  log_prior <- log(base_mass)
  objective <- function(lambda) {
    logw <- log_prior + as.vector(gap %*% lambda)
    maximum <- max(logw)
    maximum + log(sum(exp(logw-maximum)))
  }
  tilted <- function(lambda) {
    logw <- log_prior + as.vector(gap %*% lambda)
    w <- exp(logw-max(logw))
    w/sum(w)
  }
  gradient <- function(lambda) as.vector(crossprod(tilted(lambda),gap))
  result <- optim(numeric(ncol(gap)),objective,gradient,method="BFGS",
                  control=list(maxit=2000L,reltol=1e-15))
  parameter <- result$par
  initial_gap <- max(abs(gradient(parameter)))
  # R's BFGS uses a relative objective criterion. Retain its last gap.
  # A local Newton step resolves residual imbalance if the criterion is
  # met before the original gradient target 1e-9. Remove constant columns.
  selected <- which(colSums(gap^2)>0)
  for (step in seq_len(4L)) {
    w <- tilted(parameter)
    observed <- as.vector(crossprod(w,gap))
    if (max(abs(observed))<=1e-9) break
    z <- gap[,selected,drop=FALSE]
    h <- crossprod(z * sqrt(w)) - tcrossprod(observed[selected])
    update <- qr.solve(h,observed[selected],tol=1e-11)
    candidate <- parameter
    candidate[selected] <- candidate[selected] - update
    if (max(abs(gradient(candidate)))>=max(abs(observed))) break
    parameter <- candidate
  }
  w <- tilted(parameter)
  attained <- max(abs(gradient(parameter)))
  stopifnot(all(is.finite(w)),all(w>=0),abs(sum(w)-1)<1e-10)
  list(mass=w,converged=attained<=1e-9,max_std_gap=attained,initial_gap=initial_gap,
       bfgs_success=result$convergence==0L)
}

# Coarsened exact matching. Each continuous covariate is cut at the focal
# group's territory-weighted thirds. A cell without comparator support
# contributes to neither side's adjusted response.
coarse_match <- function(d,focal,comparison,
                         fields=c("ac_ctrl","ac_change","ub_ctrl","me3_ctrl_adult_other","log2_width")) {
  q <- d$n_bins
  cells <- integer(nrow(d))
  breaks <- list()
  for (name in fields) {
    value <- d[[name]]
    cuts <- territory_cutoffs(value[focal],q[focal],3L)
    cells <- 3L*cells + findInterval(value,cuts)
    breaks[[name]] <- cuts
  }
  t <- cells[focal] + 1L
  c <- cells[comparison] + 1L
  bins <- 3L^length(fields)
  mass <- function(group,ids) {
    totals <- rowsum(matrix(q[ids],ncol=1L),group)
    x <- numeric(bins)
    x[as.integer(rownames(totals))] <- totals[,1L]
    x
  }
  first <- mass(t,focal)
  second <- mass(c,comparison)
  matched <- second[t]>0
  multiplier <- first[c]/second[c]
  list(mass=multiplier*q[comparison],included=matched,
       support=sum(q[focal][matched])/sum(q[focal]),cell=cells,cuts=breaks)
}

# Measure standardized differences in the focal distribution's SD units.
# The own-control H3K27me3 term is diagnostic, never a main balancing term.
standardized_difference <- function(d,focal,comparison,first,second,fields) {
  vapply(fields,function(name) {
    t <- d[[name]][focal]
    c <- d[[name]][comparison]
    avg <- weighted.mean(t,first)
    spread <- sqrt(weighted.mean((t-avg)^2,first))
    if (spread>0) (avg-weighted.mean(c,second))/spread else NA_real_
  },numeric(1))
}

# A weight on territory becomes a multiplier on counts after dividing by
# the number of 50 bp bins in its segment. The focal group uses observed
# counts in all entropy fits and the matched subset for the coarsened fit.
matched_response <- function(d,focal,comparison,design,method="ebal",details=FALSE) {
  q <- d$n_bins
  wt <- q[focal]
  wc <- q[comparison]
  raw_t <- pair_response(d,focal)
  raw_c <- pair_response(d,comparison)
  if (method=="cem3") {
    fit <- coarse_match(d,focal,comparison)
    keep <- fit$included
    if (details) support <- fit$support
  } else {
    target <- weighted_moments(design[focal,,drop=FALSE],wt)
    fit <- balance_territory(design[comparison,,drop=FALSE],wc,target)
    keep <- rep(TRUE,length(wt))
    if (details) support <- 1
  }
  adjusted_t <- pair_response(d,focal[keep])
  adjusted_c <- pair_response(d,comparison,fit$mass/wc)
  values <- c(raw=raw_t-raw_c,adjusted=adjusted_t-adjusted_c)
  if (!details) return(values)
  extra <- if (method=="ebal") fit else list(converged=NA,max_std_gap=NA_real_,
                                             initial_gap=NA_real_,bfgs_success=NA)
  summary <- data.table(n_treated=length(focal),n_comp=length(comparison),
                        E_treated=raw_t,E_comp_raw=raw_c,excess_raw=values[1],
                        E_comp_adj=adjusted_c,excess_adj=values[2],ess_comp=effective_n(fit$mass),
                        treated_territory_kept=support,converged=extra$converged,
                        max_std_gap=extra$max_std_gap,
                        E_treated_kept=if(method=="cem3") adjusted_t else NA_real_)
  report <- c(balance_terms,"ub_change","me3_ctrl_own_diag")
  before <- standardized_difference(d,focal,comparison,wt,wc,report)
  after <- standardized_difference(d,focal[keep],comparison,wt[keep],fit$mass,report)
  balance <- data.table(covariate=report,smd_before=before,smd_after=after)
  weights <- data.table(seg=d$seg[comparison],bins=wc,territory_mass=fit$mass,multiplier=fit$mass/wc)
  list(summary=summary,balance=balance,weights=weights,focal_ids=d$seg[focal[keep]],
       initial_gap=extra$initial_gap,bfgs_success=extra$bfgs_success)
}

# Recompute the target distribution and every weight after omitting one
# chromosome. Resampling a fixed set of fitted weights would understate which
# aspects of the comparison depend on a chromosome.
leave_chromosome <- function(d,focal,comparison,design,method="ebal") {
  values <- t(vapply(paste0("chr",1:19),function(chr) {
    ti <- focal[d$chrom[focal]!=chr]
    ci <- comparison[d$chrom[comparison]!=chr]
    matched_response(d,ti,ci,design,method)
  },numeric(2)))
  se <- sqrt(18/19*colSums(sweep(values,2L,colMeans(values))^2))
  list(se=se,omissions=data.table(omitted=rownames(values),raw=values[,1L],adjusted=values[,2L]))
}
