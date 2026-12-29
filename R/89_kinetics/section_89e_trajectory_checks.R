# 89_kinetics/section_89e_trajectory_checks.R
# Does the closed form conserve mass and recover known rates, even at equality?
# Unit is a simulated composition, path, rate pair and time. No genomic data.
# Inputs are the stated rate pairs, times and original NumPy draw specification.
# Outputs in 89_kinetics/tables are known_rates.tsv and simulated_rates.tsv.
# Working directory is research/R
# Rscript 89_kinetics/section_89e_trajectory_checks.R

source("89_kinetics/two_steps.R")
source("shared/precision.R")
source("shared/formats.R")
tables <- "89_kinetics/tables"
paths <- c("loss","gain")
initial <- c(U=38,M=50,H=12)
pairs <- data.frame(a=c(.01,.3,1,.99999999,3,5),b=c(.07,2,1,1,.02,3))
times <- c(0,.001,.74,1,1.6,5)
seed <- 600381L
replicates <- 120L

# 1. Test an endpoint generated at t=1. Fit it like a control, then
# compare the trajectory with independent numerical integration of the
# differential equations. A no-change endpoint identifies neither rate.
trial <- function(kind,start,a,b,time) {
  truth <- list(path=kind,first=a,second=b)
  end <- predict_steps(truth,start,1)[1, ]
  fit <- fit_steps(start,end,kind)
  expected <- predict_steps(truth,start,time)[1, ]
  predicted <- predict_steps(fit,start,time)[1, ]
  integrated <- integrate_states(generator(kind,fit$first,fit$second),start,time)
  if (fit$status!="fitted" || abs(fit$first-a)>1e-8+1e-7*a ||
      abs(fit$second-b)>1e-8+1e-7*b || min(predicted)< -1e-7 ||
      abs(sum(predicted)-100)>1e-7 ||
      any(abs(predicted-integrated)>2e-8+1e-8*abs(predicted))) {
    print(list(start=start,kind=kind,a=a,b=b,time=time,fit=fit))
    stop("Rate or integration failure")
  }
  # Near a vanished species it is hard to recover time from a rounded
  # total. Retain these values but leave that inverse test blank.
  recovered <- NA_real_
  if (min(expected)>1e-6) {
    recovered <- time_for_total(fit,start,100-expected[["U"]])
    if(abs(recovered-time)>2e-6) stop("Time recovery at ",kind," ",a," ",b," ",time)
  }
  data.frame(kind,U=start[["U"]],M=start[["M"]],H=start[["H"]],a,b,t=time,
             U_end=expected[["U"]],M_end=expected[["M"]],H_end=expected[["H"]],
             a_fitted=fit$first,b_fitted=fit$second,time_recovered=recovered,
             integration_error=max(abs(predicted-integrated)),mass_error=sum(predicted)-100)
}
print(trial("loss",initial,1,1,5))
known <- list()
for (path in paths) {
  stopifnot(fit_steps(initial,initial,path)$status=="first species fails to decline")
  for (j in seq_len(nrow(pairs))) for (time in times)
    known[[length(known)+1]] <- trial(path,initial,pairs$a[j],pairs$b[j],time)
}
grid <- do.call(rbind,known)
write_precise(grid,file.path(tables,"known_rates.tsv"))

# 2. Preserve the generator, vector lengths, distributions and order of
# draws across the two directions. NumPy supplies only random numbers.
# Transform, fit and integrate in R. The draws were originally regenerated
# from this specification, without a stored series of outcomes.
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(seed)
random <- list()
for(path in paths) for(i in seq_len(replicates)) {
  start <- 100*array_from_file(rng$dirichlet(c(3,4,1.5)))
  names(start) <- c("U","M","H")
  rates <- exp(array_from_file(rng$uniform(-3,2,2L)))
  t <- reticulate::py_to_r(rng$uniform(.02,1.8))
  row <- trial(path,start,rates[1],rates[2],t)
  row$case <- i
  random[[length(random)+1]] <- row
}
varied <- do.call(rbind,random)
write_precise(varied,file.path(tables,"simulated_rates.tsv"))
cat(nrow(grid),"known cases and",nrow(varied),"simulations saved under",tables,"\n")
cat("Largest integration error in percentage points",max(grid$integration_error,varied$integration_error),"\n")
