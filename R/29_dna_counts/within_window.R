# 29_dna_counts/within_window.R
# Select dyads with the named policy before forming any pool mean.
# The incidence matrix contains a row for every interval, including
# empty intervals, and a column for each distinct covered CpG.
window_incidence <- function(membership,n_windows) {
  Matrix::sparseMatrix(i=membership$region,j=membership$site,
       x=rep(1,length(membership$site)),dims=c(n_windows,nrow(membership$dyads)))
}
window_values <- function(policy,inputs,incidence,dyads) {
  selected <- dyads[[policy]]
  join <- incidence[,selected,drop=FALSE]
  total <- function(z) as.matrix(join%*%z[selected,,drop=FALSE])
  ncg <- as.integer(Matrix::rowSums(join))
  mismatch <- as.integer(join%*%as.double(dyads$mismatch[selected]))
  valid <- pmax(ncg,1L)
  if (startsWith(policy,"legacy")) {
    values <- list(mc=total(inputs$old_m)/valid,hmc=total(inputs$old_h)/valid)
  } else {
    depth <- total(inputs$depth)
    # Pooling gives each read equal weight within an interval.
    # The other summaries give a shallow CpG the same weight as
    # a deep one. A zero-depth site has zero weight throughout.
    fraction <- function(count) {
      if (policy=="pooled") return(total(count)/pmax(depth,1))
      total(count/pmax(inputs$depth,1L))/valid
    }
    values <- list(mc=fraction(inputs$m),hmc=fraction(inputs$h),full=fraction(inputs$mod),
        unknown=fraction(inputs$mod-inputs$m-inputs$h),depth=depth/valid,
        excluded=total(inputs$total-inputs$depth)/valid)
    gap <- values$full-values$mc-values$hmc-values$unknown
    stopifnot(max(abs(gap))<1e-12)
  }
  for (k in names(values)) {
    z <- values[[k]]
    if (k %in% c("mc","hmc","full","unknown")) stopifnot(min(z)>=0,max(z)<1+1e-12)
    z[ncg==0L,] <- NA_real_
    values[[k]] <- z
  }
  list(ncg=ncg,mismatch=mismatch,values=values)
}

# Independent direct checks repeat the arithmetic on the sampled
# windows, without the sparse membership table.
direct_window <- function(policy,input,which_sites) {
  x <- function(z) z[which_sites,,drop=FALSE]
  if (startsWith(policy,"legacy"))
    return(list(mc=colMeans(x(input$old_m)),hmc=colMeans(x(input$old_h))))
  depth <- x(input$depth)
  fraction <- function(z) {
    if (policy=="pooled") colSums(x(z))/colSums(depth) else colMeans(x(z)/depth)
  }
  list(mc=fraction(input$m),hmc=fraction(input$h),full=fraction(input$mod),
      unknown=fraction(input$untyped),depth=colMeans(depth),excluded=colMeans(x(input$total)-depth))
}
