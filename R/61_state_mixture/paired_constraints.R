# 61_state_mixture/paired_constraints.R
# A normal mixture pair implies a rank-one matrix Z[mutant,control].
# Any true pair lies inside the larger set of nonnegative matrices with
# unit total. An infeasible larger set rules out every actual pair under
# these constraints. A feasible higher-rank matrix is inconclusive.

marker_ratios <- function() {
  pairs <- quantitative_pairs
  for (prefix in c("specific/","bright/")) {
    for (state in state_names[-1]) pairs[[length(pairs)+1L]] <- paste0(prefix,c(state,"P63mat"))
  }
  for (k in c(0,1,3)) pairs[[length(pairs)+1L]] <- paste0("similar/G",c(k,2))
  stopifnot(length(pairs)==47L)
  pairs
}
uses_matching <- function(spec) spec$mode=="main" && spec$split=="11" && spec$assay=="end"
ratio_sets <- function(spec) {
  raw <- primary_pairs[1:3]
  pairs <- list(three=raw,fifteen=combn(primary_targets[1:6],2,simplify=FALSE),
                joint=c(raw,marker_ratios()))
  if (uses_matching(spec)) {
    paired <- lapply(raw,function(p) paste0("matched/",p))
    pairs$markers <- marker_ratios()
    pairs$matched <- paired
    pairs$matched_age <- paired[-1]
    pairs$all <- c(raw,paired,marker_ratios())
  }
  pairs
}

# Each row has one normal profile and twelve laboratory signals. The added
# matched groups use normal reference weights fitted without laboratory ATAC.
paired_data <- function(inputs,matched,spec,classes,role="test") {
  record <- model_panels(inputs,spec)
  profile <- as.matrix(record$d[classes])
  lab <- record$v
  if (uses_matching(spec)) {
    m <- matched$reference
    fits <- subset(m$effects,context=="reference" & classes=="states" & assay=="end" & train==spec$train)
    for (pair in primary_pairs[1:3]) {
      id <- fits$fit_id[fits$group==pair[1] & fits$comparison==pair[2]]
      stopifnot(length(id)==1L)
      p <- m$profiles[m$profiles$fit_id==id & m$profiles$role==role,]
      stopifnot(all(p$ref==spec$reference))
      p <- rbind(p[c("state","a","b")],data.frame(state="uniform",a=1,b=1))
      y <- subset(m$libraries,fit_id==id & assay=="end")
      labels <- paste0("matched/",pair)
      normal <- t(as.matrix(p[match(classes,p$state),c("a","b")]))
      observed <- as.matrix(y[match(c("a","b"),y$side),bulk_names])
      rownames(normal) <- rownames(observed) <- labels
      profile <- rbind(profile,normal)
      lab <- rbind(lab,observed)
    }
  }
  stopifnot(identical(rownames(lab),rownames(profile)),all(profile>0),all(is.finite(profile)))
  list(profile=profile,lab=lab)
}

# For numerator a and denominator b, the ratio of predicted folds is
# (a' Z b)/(b' Z a). Flatten in mutant-major order to preserve labels.
product_row <- function(a,b) as.vector(t(outer(a,b)))
paired_design <- function(data,pairs) {
  a <- vapply(pairs,"[[","",1L)
  b <- vapply(pairs,"[[","",2L)
  r <- data$profile
  products <- function(first,second) {
    t(vapply(seq_along(pairs),function(i)
      product_row(r[first[i],],r[second[i],]),numeric(ncol(r)^2)))
  }
  p <- products(a,b)
  q <- products(b,a)
  ctrl <- seq_len(ncol(r))
  ctrl <- ctrl/sum(ctrl)
  mut <- rev(ctrl)
  matrix <- product_row(mut,ctrl)
  delta <- expected_fold(r,ctrl,mut)
  names(delta) <- rownames(r)
  stopifnot(max(abs(log2((p%*%matrix)/(q%*%matrix))-delta[a]+delta[b]))<1e-12)
  z <- linearized(data$lab)
  observed <- constraint_effect(z[a,,drop=FALSE]-z[b,,drop=FALSE])
  list(p=p,q=q,observed=observed,names=paste(a,b,sep="__"),a=a,b=b)
}

# A restriction on the control composition must hold conditionally at
# every mutant class. Majority additionally constrains every control column.
paired_prior <- function(classes,origin) {
  n <- length(classes)
  if (origin=="free") return(matrix(numeric(),nrow=0L,ncol=n*n))
  granule <- state_indicator(classes,"granule")
  mature <- state_indicator(classes,"P63mat")
  earlier <- state_indicator(classes,"earlier")
  terms <- list()
  for (j in seq_len(n)) {
    one <- diag(n)[j,]
    given <- paste0("_given_",classes[j])
    if (origin=="majority") {
      terms[[paste0("ctrl_granule",given)]] <- product_row(one,.5-granule)
      terms[[paste0("mut_granule",given)]] <- product_row(.5-granule,one)
    } else {
      stopifnot(origin=="dominant")
      terms[[paste0("ctrl_mature",given)]] <- product_row(one,.70-mature)
      terms[[paste0("ctrl_early",given)]] <- product_row(one,earlier-.02)
    }
  }
  do.call(rbind,terms)
}

# Divide each inequality by its largest unscaled product. The scale
# is positive, so this improves conditioning without reversing its sign.
paired_inequalities <- function(p,q,delta,width,extra,prior) {
  scale <- pmax(apply(p,1,max),apply(q,1,max))
  lower <- array_from_file(np_lp$exp2(array(delta-width-extra)))
  upper <- array_from_file(np_lp$exp2(array(delta+width+extra)))
  rbind((p-upper*q)/scale,(lower*q-p)/scale,prior)
}
feasible_matrix <- function(A) {
  z <- feasible_weights(A,rep(1,ncol(A)))
  if (!is.null(z)) stopifnot(max(A%*%z)<1e-6)
  z
}

# Maximize a common positive lower bound for the weighted sum of
# inequality rows. If each column is positive, no nonnegative unit-total
# matrix can have a nonpositive weighted sum. This is a certificate.
positive_certificate <- function(A) {
  n <- nrow(A)
  weights <- solve_linear(cbind(-t(A),1),c(rep(0,n),1),c(rep(1,n),0))[1:n]
  weights <- pmax(0,weights)
  weights <- weights/sum(weights)
  gap <- min(crossprod(weights,A))
  stopifnot(gap>1e-9)
  list(weights=weights,margin=gap)
}
solve_pairs <- function(data,design,classes,origin,rule) {
  prior <- paired_prior(classes,origin)
  labels <- c(paste("upper",design$names),paste("lower",design$names),rownames(prior))
  observed <- design$observed
  width <- allowance(observed,rule)
  restrict <- function(pad) paired_inequalities(design$p,design$q,observed$effect,width,pad,prior)
  A <- restrict(0)
  z <- feasible_matrix(A)
  valid <- !is.null(z)
  proof <- data.frame(term=character(),weight=numeric())
  lower <- upper <- gap <- 0
  if (!valid) {
    certificate <- positive_certificate(A)
    gap <- certificate$margin
    keep <- certificate$weights>0
    proof <- data.frame(term=labels[keep],weight=certificate$weights[keep])
    # Find the least additional log2 error, retaining an admissible example
    # at the high endpoint and a second infeasibility check near the low one.
    upper <- max(abs(observed$effect))+.005
    z <- feasible_matrix(restrict(upper))
    stopifnot(!is.null(z))
    while (upper-lower>.0005) {
      mid <- (lower+upper)/2
      candidate <- feasible_matrix(restrict(mid))
      if (is.null(candidate)) lower <- mid else {
        upper <- mid
        z <- candidate
      }
    }
    if (lower>.001) positive_certificate(restrict(lower-.0005))
  }
  predicted <- as.vector(log2((design$p%*%z)/(design$q%*%z)))
  stopifnot(max(abs(predicted-observed$effect)-width)<=upper+.001)
  weights <- matrix(z,length(classes),byrow=TRUE,dimnames=list(classes,classes))
  rank <- sum(svd(weights,nu=0,nv=0)$d>1e-7)
  at_margins <- expected_fold(data$profile,colSums(weights),rowSums(weights))
  names(at_margins) <- rownames(data$profile)
  marginal <- at_margins[design$a]-at_margins[design$b]
  summary <- data.frame(compatible_outer=valid,n_ratios=length(design$a),n_states=length(classes),
    extra_lo=lower,extra_hi=upper,rank=rank,certificate_margin=gap,
    error_of_marginal_pair=max(abs(marginal-observed$effect)-width))
  observations <- data.frame(name=design$names,effect=observed$effect,se=observed$se,allowed=width,
    outer_prediction=predicted,marginal_prediction=marginal,row.names=NULL)
  entries <- data.frame(case=rep(classes,each=length(classes)),control=classes,value=z)
  list(summary=summary,proof=proof,observations=observations,outer=entries[z>1e-12,])
}

# Selection/reference swaps share the same twelve laboratory observations.
paired_settings <- function(experiment) {
  arms <- list()
  for (arm in c("F","M")) {
    if (experiment=="primary") {
      arm_rows <- specification(train=arm,classes=rep(c("states","fine_bg"),each=6L))
      arms[[arm]] <- data.frame(arm_rows,origin=rep(c("free","majority","dominant"),each=2L),
                                rule=c("simultaneous","marginal"))
    } else {
      variants <- rbind(specification(train=arm,split="22"),
        specification(train=arm,mode=c("wide","buffer","partial")),
        specification(train=arm,assay=c("end_dup","mid")))
      arms[[arm]] <- data.frame(variants[rep(1:6,each=2L),],origin=c("free","dominant"),
                                rule="simultaneous",row.names=NULL)
    }
  }
  do.call(rbind,arms)
}
