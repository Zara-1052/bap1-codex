# 57_em/outside_profiles.R
# Use an independent animal or study to orient both strands before
# comparing the lab signal. Input rows follow the 57f registry.
outside_profiles <- function(registry) {
  wgbs <- registry$WGBS
  public <- list()
  for (name in c("seven_weeks","older")) {
    pair <- if (name=="seven_weeks") 1:2 else 3:4
    n <- wgbs[,pair,,2]
    valid <- registry$same_mm9 & apply(n,1,min)>=3L
    rate <- wgbs[,pair,,1]/n
    value <- 100*((rate[,1,]+rate[,2,])/2)
    value[!valid,] <- NA_real_
    public[[name]] <- value
  }
  # Four libraries in mouse order. Combine technical counts within
  # each mouse first. Require five valid calls on every side and lane.
  q <- registry$nano
  n <- q[,,,1]+q[,,,2]+q[,,,3]
  valid <- apply(n,1,min)>=5L
  m <- q[,,,1]+q[,,,2]
  rate <- (m[,c(1,3),]+m[,c(2,4),])/(n[,c(1,3),]+n[,c(2,4),])
  value <- 100*((rate[,1,]+rate[,2,])/2)
  value[!valid,] <- NA_real_
  public$nanopore <- value
  public
}
