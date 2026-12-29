# 61_state_mixture/shared_projection.R
# Covariance of the signal repeated across laboratory collections.
# Normal coefficients are unconstrained and may be negative.
bases <- list(adult_gc="P63mat",mature=c("P63mat",other_states),
              P14_and_P63=c("P63mat","P14diff","P14mat"),granule=granule_states,
              states=state_names,fine=model_states("fine"))
projection_sites <- function(elements,panels,context) {
  rule <- eligible_sites(elements,context)
  sites <- list(whole=which(rule$keep),away=which(rule$anchor),
                proximal_to_targets=which(rule$keep & !rule$anchor),distal=which(rule$keep & elements$primary))
  selected <- c("G_all","G_both","G_neither","L_all","L_acloss","L_rest")
  p <- panels[panels$mode==context & panels$split=="11" & panels$name %in% selected,]
  c(sites,setNames(lapply(p$ordered_ids,function(i) i+1L),p$name))
}

# For stacked features X and measurements Y, form the cross-products
# of the projected Y from the covariance blocks. Only supported eigenvectors
# contribute. Check that the residual covariance is positive semidefinite.
project_covariance <- function(cov,k=12L) {
  i <- seq_len(ncol(cov)-k)
  xx <- cov[i,i,drop=FALSE]
  xy <- cov[i,-i,drop=FALSE]
  yy <- cov[-i,-i,drop=FALSE]
  decomposition <- eigen(xx,symmetric=TRUE)
  keep <- decomposition$values>max(decomposition$values)*1e-10
  basis <- decomposition$vectors[,keep,drop=FALSE]
  u <- crossprod(basis,xy)/sqrt(decomposition$values[keep])
  projected <- crossprod(u)
  residual <- eigen(yy-projected,symmetric=TRUE,only.values=TRUE)$values
  stopifnot(min(residual)> -1e-7*max(1,sum(diag(yy))))
  list(full=yy,projected=projected,rank=sum(keep))
}
population_covariance <- function(x) crossprod(sweep(x,2,colMeans(x),"-"))/nrow(x)

# Equal weights within collection and genotype. The omitted samples never
# contribute to the genotype or control contrast after recalibration.
collection_coefficients <- function(remove=integer(),control_only=FALSE) {
  coefficients <- lapply(names(pool_rows),function(name) {
    use <- batch==name & !seq_along(batch) %in% remove
    c <- use & !mutant
    m <- use & mutant
    stopifnot(any(c),any(m))
    if (control_only) c/sum(c) else m/sum(m)-c/sum(c)
  })
  do.call(cbind,coefficients)
}
projected_signal <- function(fit,remove=integer()) {
  cross <- function(weights) {
    total <- crossprod(weights,fit$full%*%weights)
    span <- crossprod(weights,fit$projected%*%weights)
    fraction <- if (total[1,2]>1e-12) span[1,2]/total[1,2] else NA_real_
    list(total=total,span=span,fraction=fraction)
  }
  delta <- cross(collection_coefficients(remove))
  controls <- cross(collection_coefficients(remove,TRUE))
  all <- delta$total[1,2]
  shared <- delta$span[1,2]
  transfer <- if (all>1e-12) (2*shared-diag(delta$span))/all else c(NA_real_,NA_real_)
  data.frame(total=all,in_span=shared,residual=all-shared,fraction=delta$fraction,
    predicted_MJ=transfer[1],predicted_JM=transfer[2],march=delta$total[1,1],july=delta$total[2,2],
    projected_march=delta$span[1,1],projected_july=delta$span[2,2],control_total=controls$total[1,2],
    control_span=controls$span[1,2],control_fraction=controls$fraction,row.names=NULL)
}
projection_checks <- function(fit) {
  full <- projected_signal(fit)
  omit <- do.call(rbind,lapply(1:12,function(i) projected_signal(fit,i)))
  full$leave_library_min <- min(omit$fraction,na.rm=TRUE)
  full$leave_library_max <- max(omit$fraction,na.rm=TRUE)
  full$leave_library_residual_min <- min(omit$residual)
  full$leave_library_total_min <- min(omit$total)
  # In each collection the contrast has magnitude 1/3 rather than the
  # pooled 1/6. The cross-product is therefore scaled by four.
  i <- pool_rows$March
  j <- pool_rows$July
  parts <- list(total=fit$full,in_span=fit$projected,residual=fit$full-fit$projected)
  for (name in names(parts)) {
    scores <- rowSums((assignments[,i]%*%(4*parts[[name]][i,j]))*assignments[,j])
    stopifnot(any(abs(scores-full[[name]])<1e-10))
    full[[paste0("perm_",name)]] <- sum(abs(scores)>=abs(full[[name]])-1e-12)
  }
  full
}

# Hold out a chromosome by subtracting its raw sufficient statistics,
# then re-center on the remaining elements. This changes both projection
# and response covariance, keeping each library normalization fixed.
chromosome_moments <- function(data,chr) {
  stats <- lapply(autosomes,function(label) {
    v <- data[chr==label,,drop=FALSE]
    list(n=nrow(v),s=colSums(v),ss=crossprod(v))
  })
  n <- sum(vapply(stats,"[[",0,"n"))
  s <- Reduce("+",lapply(stats,"[[","s"))
  ss <- Reduce("+",lapply(stats,"[[","ss"))
  center <- function(n,s,ss) ss/n-tcrossprod(s/n)
  list(full=center(n,s,ss),dropped=lapply(stats,function(part)
    center(n-part$n,s-part$s,ss-part$ss)))
}

# Independently obtain fitted values by least squares on all centered
# sites. Squaring the singular-value threshold gives the covariance cutoff.
direct_projection <- function(data,fit,k=12L) {
  centered <- sweep(data,2,colMeans(data),"-")
  i <- seq_len(ncol(data)-k)
  x <- centered[,i,drop=FALSE]
  y <- centered[,-i,drop=FALSE]
  sv <- svd(x,nv=0L)
  keep <- sv$d>max(sv$d)*1e-5
  u <- sv$u[,keep,drop=FALSE]
  fitted <- u%*%crossprod(u,y)
  residuals <- (y-fitted)%*%collection_coefficients()
  checks <- data.frame(rank=sum(keep),full=max(abs(crossprod(y)/nrow(data)-fit$full)),
    projected=max(abs(crossprod(fitted)/nrow(data)-fit$projected)),
    residual=abs(mean(residuals[,1]*residuals[,2])-projected_signal(fit)$residual))
  stopifnot(checks$rank==fit$rank,max(checks[-1L])<2e-8)
  checks
}

# Give each baseline × GC × start-proximity stratum a separate intercept
# and coefficients. Quantile labels keep ties in the lower group.
stratum_projection <- function(elements,reference,signal,i) {
  x <- reference[i,state_names,drop=FALSE]
  y <- signal[i,]
  quintile <- quantile_band(x[,1],5L)-1L
  quartile <- quantile_band(elements$gc[i],4L)-1L
  proximal <- elements$tss_distance[i]<=2000
  label <- quintile+5L*quartile+20L*proximal
  stopifnot(!anyNA(label))
  total <- projected <- matrix(0,12,12)
  rank <- 0
  for (group in sort(unique(label))) {
    use <- label==group
    fit <- project_covariance(crossprod(cbind(1,x[use,],y[use,])))
    total <- total+fit$full
    projected <- projected+fit$projected
    rank <- rank+fit$rank
  }
  global_mean <- tcrossprod(colMeans(y))
  total <- total/length(i)-global_mean
  projected <- projected/length(i)-global_mean
  stopifnot(max(abs(total-population_covariance(y)))<1e-9)
  list(fit=list(full=total,projected=projected,rank=rank-1),
       memberships=data.frame(id=i-1L,quintile=quintile,quartile=quartile,proximal=proximal,stratum=label))
}
