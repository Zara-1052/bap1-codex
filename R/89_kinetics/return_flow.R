# 89_kinetics/return_flow.R
# 89i and 89j use the same bounded fit. R supplies both residuals,
# their inputs and the acceptance criteria. SciPy handles only the
# numerical least-squares minimization. Matrix evaluates exp(t G).
source("89_kinetics/two_steps.R")
source("shared/formats.R")
least_squares <- reticulate::import("scipy.optimize")$least_squares

advance <- function(g,start,t) {
  as.matrix(Matrix::expm(t*g) %*% start)[,1]
}

# At a fixed return rate, minimize the two control endpoint errors.
# Log coordinates impose positive rates. Try the two-step solution plus
# a second, faster initial pair to check convergence to the same roots.
fit_return <- function(start,end,path,back) {
  prior <- fit_steps(start,end,path)
  if (prior$status!="fitted") stop(prior$status)
  baseline <- c(prior$first,prior$second)
  errors <- function(log_rates) {
    rates <- exp(log_rates)
    g <- generator(path,rates[1],rates[2],back)
    predicted <- advance(g,start,1)
    unname((predicted-end)[c("M","H")])
  }
  one_start <- function(add) {
    initial <- baseline+add
    fit <- least_squares(errors,log(initial),bounds=reticulate::tuple(-13,7),
                         gtol=1e-10,ftol=1e-12,xtol=1e-12,max_nfev=500L)
    rates <- exp(fit$x)
    accepted <- fit$success && max(abs(fit$fun))<1e-6
    data.frame(initial_a=initial[1],initial_b=initial[2],a=rates[1],b=rates[2],
       residual_M=fit$fun[1],residual_H=fit$fun[2],evaluations=fit$nfev,accepted)
  }
  solutions <- rbind(one_start(0),one_start(back+1))
  accepted <- as.matrix(solutions[solutions$accepted,c("a","b")])
  if (nrow(accepted)==0) return(list(solutions=solutions))
  if (nrow(accepted)==2 && any(abs(accepted[1, ]-accepted[2, ])>1e-6+1e-5*abs(accepted[2, ]))) {
    print(solutions)
    stop("The two starting points imply different rates")
  }
  a <- accepted[1,1]
  b <- accepted[1,2]
  if (back==0) stopifnot(max(abs(c(a,b)-baseline))<1e-7)
  g <- generator(path,a,b,back)
  error <- integrate_states(g,start,1)-end
  stopifnot(max(abs(error))<2e-6)
  list(g=g,a=a,b=b,solutions=solutions,prior=prior,integration_error=max(abs(error)))
}

# Match the mutant total along this curve. Test every adjacent pair of
# grid points, refine each sign change and retain the range over crossings.
# A tangency inside a grid cell with no sign change would be invisible.
match_return <- function(x,path,back) {
  fit <- fit_return(x["P12_ctrl", ],x["adult_ctrl", ],path,back)
  if (is.null(fit$g))
    return(list(result=data.frame(status="no feasible fit found"),solutions=fit$solutions))
  g <- fit$g
  start <- x["P12_mut", ]
  adult <- x["adult_mut", ]
  if (back==0) {
    original <- predict_steps(fit$prior,start,.74)[1, ]
    stopifnot(max(abs(original-advance(g,start,.74)))<1e-7)
  }
  times <- seq(0,1,length.out=251)
  states <- t(vapply(times,function(t) advance(g,start,t),start))
  stopifnot(min(states)> -1e-6,max(abs(rowSums(states)-100))<1e-6)
  gap <- states[,"U"]-adult[["U"]]
  edges <- which(head(gap,-1)*tail(gap,-1)<=0)
  grid <- data.frame(time=times,states,gap_U=gap)
  result <- data.frame(a=fit$a,b=fit$b,formation=g["M","U"],
    first_oxidation=g["H","M"],further_oxidation=g["U","H"],
    initializations=sum(fit$solutions$accepted),grid_hmax=max(states[,"H"]),
    h_obs=adult[["H"]],roots=length(edges),control_error=fit$integration_error,
    status="no crossing between observed endpoints",row.names=NULL)
  if (length(edges)) {
    gap_at <- function(t) advance(g,start,t)[["U"]]-adult[["U"]]
    crossing <- function(j) uniroot(gap_at,times[c(j,j+1)],tol=1e-13)$root
    roots <- unique(vapply(edges,crossing,0))
    h <- vapply(roots,function(t) advance(g,start,t)[["H"]],0)
    result$status <- "fitted"
    result$t_min <- min(roots)
    result$t_max <- max(roots)
    result$h_min <- min(h)
    result$h_max <- max(h)
    result$h_miss_low <- adult[["H"]]-max(h)
    result$h_miss_high <- adult[["H"]]-min(h)
  }
  list(result=result,solutions=fit$solutions,grid=grid,g=g)
}
