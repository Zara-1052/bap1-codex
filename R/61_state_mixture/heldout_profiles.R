# 61_state_mixture/heldout_profiles.R
# How large a contrast can any two mixtures attain on the test series?
# Each vertex is either a selected pure class, or a selected class at the
# required floor plus one other normal class at the remaining weight.
vertex_span <- function(a,b,member,floor) {
  stopifnot(min(a,b)>0,any(member))
  numerator <- outer(floor*a[member],(1-floor)*a,"+")
  denominator <- outer(floor*b[member],(1-floor)*b,"+")
  diff(range(log2(numerator/denominator)))
}
maximum_floor <- function(a,b,member,needed) {
  if (vertex_span(a,b,member,0)<needed) return(NA_real_)
  if (vertex_span(a,b,member,1)>=needed) return(1)
  lo <- 0
  hi <- 1
  while (hi-lo>1e-5) {
    mid <- (lo+hi)/2
    if (vertex_span(a,b,member,mid)<needed) hi <- mid else lo <- mid
  }
  hi
}

# On one collection the linearization mean comes only from those six
# preparations. The remaining entries are excluded from single_collection().
weighted_endpoint <- function(values,test) {
  if (test=="all") {
    z <- linearized(values)
    return(library_effect(z[1,]-z[2,],exact=FALSE))
  }
  z <- matrix(NA_real_,nrow=2L,ncol=length(mutant))
  for (g in c(FALSE,TRUE)) {
    j <- batch==test & mutant==g
    mu <- rowMeans(values[,j])
    z[,j] <- log2(mu)+(values[,j]/mu-1)/log(2)
  }
  single_collection(z[1,]-z[2,],test)
}
heldout_markers <- function(inputs,arm,test,classes) {
  d <- model_panels(inputs,specification(train=arm))
  i <- d$d$kind!="target"
  markers <- d$d[i,]
  if (test=="all") return(marker_model(markers,classes,rule="simultaneous"))
  a <- d$v[i,batch==test & !mutant]
  b <- d$v[i,batch==test & mutant]
  ctrl <- rowMeans(a)
  mut <- rowMeans(b)
  markers$effect <- log2(mut/ctrl)
  markers$se <- sqrt((apply(a,1,var)/ctrl^2+apply(b,1,var)/mut^2)/3)/log(2)
  model <- marker_model(markers,classes,rule="point")
  model$width <- markers$se*qt(1-.025/nrow(markers),4)
  model
}

# Maximize the normal ratio separately for each genotype. Different
# feasible pairs can attain its two extrema, so this bound is conservative.
conditional_range <- function(model,a,b,pad) {
  A <- coefficients_at(model,pad)
  limits <- data.frame(feasible=FALSE,pred_min=NA_real_,pred_max=NA_real_,
    ctrl_hi=NA_real_,ctrl_lo=NA_real_,mut_hi=NA_real_,mut_lo=NA_real_)
  if (is.null(feasible_weights(A,model$control))) return(limits)
  limits$feasible <- TRUE
  for (side in c("ctrl","mut")) {
    f <- if (side=="ctrl") c(a,model$zero) else c(model$zero,a)
    g <- if (side=="ctrl") c(b,model$zero) else c(model$zero,b)
    for (sign in c("hi","lo")) {
      x <- solve_linear(A,f,g,maximize=sign=="hi")
      check_mixture(model,x,pad)
      limits[[paste(side,sign,sep="_")]] <- log2(sum(f*x)/sum(g*x))
    }
  }
  limits$pred_min <- limits$mut_lo-limits$ctrl_hi
  limits$pred_max <- limits$mut_hi-limits$ctrl_lo
  limits
}
