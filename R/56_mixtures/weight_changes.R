# 56_mixtures/weight_changes.R
# A fixed DNA mixture supplies one weight per cell class. Split
# changes into gains and losses of mass, which must sum to zero.
source("60_composition/mixture_bounds.R")
source("56_mixtures/reference_profiles.R")
weight_key <- c("population","method","pilot","test","source","tolerance")
read_reference <- function(folder) readRDS(file.path(folder,"reference_sets.rds"))

# Rows of x are endpoints and columns are measured cell classes.
# Minimize positive mass without an upper cap. A minimum >1 cannot
# be achieved by any pair of mixtures with weights summing to one.
minimum_reallocation <- function(x,target,width,only=NULL) {
  n <- ncol(x)
  stopifnot(all(is.finite(x)),length(width)==nrow(x),length(target)==nrow(x),all(width>=0))
  costs <- c(rep(1,n),rep(0,n))
  columns <- cbind(x,-x)
  balance <- matrix(c(rep(1,n),rep(-1,n)),nrow=1L)
  limits <- cbind(rep(0,2*n),rep(Inf,2*n))
  if (!is.null(only)) {
    # Only this cell class may lose weight. It may not gain it.
    limits[n+setdiff(seq_len(n),only),2] <- 0
    limits[only,2] <- 0
  }
  upper <- rbind(columns,-columns)
  rhs <- c(target+width,-target+width)
  fit <- linear_minimum(costs,unname(upper),as.numeric(rhs),limits,balance,matrix(0,1L,1L))
  if (is.null(fit)) return(list(minimum=NA_real_,change=NULL))
  delta <- fit$x[seq_len(n)]-fit$x[n+seq_len(n)]
  names(delta) <- colnames(x)
  total <- sum(abs(delta))/2
  fitted <- drop(x%*%delta)
  stopifnot(abs(total-fit$minimum)<=1e-7,abs(sum(delta))<=1e-7,
            all(abs(fitted-target)<=width+1e-6))
  if (!is.null(only)) stopifnot(abs(delta[only]+total)<=1e-7)
  list(minimum=total,change=delta,fitted=fitted)
}

# On the strand row, the target comes from the WGBS pilot. Total
# modification contrasts come from independent adult evoC pools.
weight_design <- function(reference,method,pilot,test) {
  columns <- reference$classes$both[[method]]
  features <- bound_types[[test]]
  slope <- reference$pilot$value[match(pilot,reference$pilot$pilot)]
  observed <- reference$targets[reference$targets$method==method,]
  values <- setNames(c(slope,observed$all),c("gain_A",observed$feature))
  x <- do.call(rbind,lapply(columns[features],function(z) z[,"full"]))
  stopifnot(all(is.finite(values[features])),identical(rownames(x),features))
  list(features=features,x=x,target=values[features],slope=slope)
}
solve_reference <- function(d,method,pilot,test,source,tolerance) {
  labels <- data.frame(population="both",method,pilot,test,source,tolerance)
  scale <- allowance[[tolerance]]
  width <- ifelse(d$features=="gain_A",scale[1],scale[2])
  only <- if (source=="granule_loss") match("Granule",colnames(d$x)) else NULL
  result <- minimum_reallocation(d$x,d$target,width,only)
  minimum <- result$minimum
  feasible <- is.finite(minimum) && minimum<=1+1e-7
  bound <- data.frame(labels,strand_value=d$slope,minimum,can_fit=feasible)
  if (is.null(result$change)) return(list(bound=bound))
  if (test=="strand") {
    reach <- if (is.null(only)) diff(range(d$x)) else d$x[1,only]-min(d$x)
    stopifnot(abs(minimum-max(0,-d$slope-width[1])/reach)<1e-7)
  }
  delta <- result$change
  solution <- data.frame(labels[rep(1,length(delta)),],cell=names(delta),net_change=unname(delta),row.names=NULL)
  fit <- data.frame(labels[rep(1,length(width)),],feature=d$features,target=d$target,
                width,fitted=result$fitted,residual=result$fitted-d$target,row.names=NULL)
  list(bound=bound,solution=solution,fit=fit)
}
