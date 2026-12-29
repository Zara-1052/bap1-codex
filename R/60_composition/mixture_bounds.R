# 60_composition/mixture_bounds.R
# Linear compatibility tests with simultaneous panel constraints.
# From research/R in mariner_env run   Rscript 60_composition/section_60o_joint_bounds.R

source("60_composition/mixture_inputs.R")

# Solve a linear objective with the bounds and inequalities supplied from R.
# A returned NULL records proven infeasibility. Solver errors remain errors.
# Check every inequality at the original 1e−6 feasibility threshold.
linear_minimum <- function(cost,upper,rhs,bounds,equality = NULL,total = NULL) {
  scipy <- reticulate::import("scipy.optimize",convert = FALSE)
  stopifnot(ncol(upper) == length(cost),length(rhs) == nrow(upper),nrow(bounds) == length(cost))
  fit <- scipy$linprog(as.numeric(cost),A_ub = upper,b_ub = rhs,A_eq = equality,b_eq = total,
                       bounds = bounds,method = "highs",options = list(threads = 1L))
  if (reticulate::py_to_r(fit$status) == 2L) return(NULL)
  if (!reticulate::py_to_r(fit$success)) stop(reticulate::py_to_r(fit$message))
  x <- array_from_file(fit$x)
  error <- max(upper %*% x-rhs,bounds[,1]-x,x-bounds[,2],0)
  if (!is.null(equality)) error <- max(error,abs(equality %*% x-total))
  if (error >= 1e-6) stop("Constraint violation of ",error)
  list(x = x,minimum = as.numeric(reticulate::py_to_r(fit$fun)),error = error)
}

# q and p are mutant and control class fractions. An extra k nonnegative
# variables bound q−p from above, so minimizing their sum gives total
# variation, half the absolute differences. The last two variables are
# a uniform genotype shift in pp and a common extra interval margin in pp.
mixture_limit <- function(s,panels,offset = 1,goal = "exchange",marker_slack = NULL,
                          level_slack = NULL,target = NULL,sign = 1,constrain_sites = TRUE) {
  k <- length(s$classes)
  p <- seq_len(k)
  q <- p+k
  moved <- q+k
  shift <- 3L*k+1L
  extra <- shift+1L
  widen <- goal %in% c("site_error","marker_error")
  constraint <- matrix(0,2L,extra)
  constraint[1,p] <- 1
  constraint[2,q] <- 1
  lhs <- cbind(-diag(k),diag(k),-diag(k),0,0)
  rhs <- rep(0,k)
  bounds <- cbind(c(rep(0,3*k),-offset,0),c(rep(1,3*k),offset,if (widen) Inf else 0))

  # Each reference profile contributes its mutant-minus-control change
  # plus the same offset. A single extra margin can relax one family.
  change <- function(profile) cbind(-profile,profile,0*profile,1,0)
  intersect_intervals <- function(profile,measured,slack,expand) {
    prediction <- change(profile)
    both <- rbind(prediction,-prediction)
    if (expand) both[,extra] <- -1
    list(matrix = both,limit = c(measured$hi,-measured$lo)+slack)
  }
  if (!is.null(marker_slack)) {
    marker <- intersect_intervals(s$markers,s$lab_marker,marker_slack,goal == "marker_error")
    lhs <- rbind(lhs,marker$matrix)
    rhs <- c(rhs,marker$limit)
  }
  if (!is.null(level_slack)) {
    for (condition in c("control","mutant")) {
      group <- if (condition == "control") p else q
      level <- matrix(0,nrow(s$markers),extra)
      level[,group] <- s$markers
      if (condition == "mutant") level[,shift] <- 1
      observed <- s$lab_marker[[condition]]
      lhs <- rbind(lhs,level,-level)
      rhs <- c(rhs,observed+level_slack,-observed+level_slack)
    }
  }
  if (constrain_sites) {
    i <- match(panels,s$lab_target$panel)
    stopifnot(!anyNA(i),length(i) > 0L)
    site <- intersect_intervals(s$targets[i, ,drop = FALSE],s$lab_target[i, ,drop = FALSE],0,goal == "site_error")
    lhs <- rbind(lhs,site$matrix)
    rhs <- c(rhs,site$limit)
  }

  # Minimize movement, common extra error, or the signed prediction at
  # one independent target. Maximization uses the negative objective.
  cost <- numeric(extra)
  if (goal == "target") {
    cost <- sign*as.numeric(change(s$targets[target, ,drop = FALSE]))
  } else if (widen) cost[extra] <- 1 else cost[moved] <- 1
  fit <- linear_minimum(cost,lhs,rhs,bounds,constraint,c(1,1))
  if (is.null(fit)) return(NULL)
  x <- fit$x
  delta <- x[q]-x[p]
  tv <- sum(abs(delta))/2
  if (goal == "exchange") stopifnot(abs(tv-fit$minimum) < 1e-6)
  predicted <- drop(s$targets %*% delta)+x[shift]
  list(objective = fit$minimum,tv = tv,offset = x[shift],residual_allowed = x[extra],
       ctrl = setNames(x[p],s$classes),mut = setNames(x[q],s$classes),predicted = predicted,
       max_error = fit$error)
}
solution_row <- function(fit) {
  data.frame(objective = fit$objective,tv = fit$tv,offset = fit$offset,residual_allowed = fit$residual_allowed,
    as.list(setNames(fit$ctrl,paste0("ctrl_",names(fit$ctrl)))),
    as.list(setNames(fit$mut,paste0("mut_",names(fit$mut)))),
    as.list(fit$predicted),check.names = FALSE,row.names = NULL)
}
