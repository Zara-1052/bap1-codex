# 89_kinetics/two_steps.R
# U, M and H always enter and leave these functions as percentages.
# Input rows are P12 control, P12 mutant, adult control and adult mutant.
endpoint_matrix <- function(x) {
  stages <- c("P12_ctrl","P12_mut","adult_ctrl","adult_mut")
  if (nrow(x)!=4 || !setequal(x$stage,stages)) {
    print(x)
    stop("Need one composition for each genotype and age")
  }
  y <- as.matrix(x[match(stages,x$stage),c("U","M","H")])
  rownames(y) <- stages
  if (!all(is.finite(y)) || max(abs(rowSums(y)-100)) > 1e-7) {
    print(y)
    stop("Each composition must add to 100%")
  }
  y
}

# In loss, M feeds H and H exits to U. In gain, U feeds M and M feeds H.
# Either path assumes a single, well mixed population and an absorbing
# third state. Rates are dimensionless over the full age interval.
sequence_of_states <- function(path) {
  switch(path, loss=c("M","H","U"), gain=c("U","M","H"), stop("Unknown path ",path))
}

# Closed form at one or more times t. For starting amounts X,Y,Z the
# equations are dX/dt = -aX, dY/dt = aX - bY, dZ/dt = bY.
# With a=b the influx term of Y is X(0) a t exp(-a t).
# Evaluate the difference of exponentials using expm1 near equal rates.
chain <- function(start,first,second,t) {
  a <- first*t
  b <- second*t
  gap <- abs(b-a)
  phi <- rep(1,length(gap))
  positive <- gap > 0
  phi[positive] <- -expm1(-gap[positive])/gap[positive]
  x <- start[[1]]*exp(-a)
  y <- start[[2]]*exp(-b) + start[[1]]*a*exp(-pmin(a,b))*phi
  cbind(x,y,z=sum(start)-x-y)
}
predict_steps <- function(model,start,t) {
  order <- sequence_of_states(model$path)
  result <- chain(start[order],model$first,model$second,t)
  colnames(result) <- order
  result[,c("U","M","H"),drop=FALSE]
}

# Fit only the control endpoints. A strictly positive path must decrease
# its first species and increase its last. Preserve failures explicitly.
fit_steps <- function(control_start,control_end,path) {
  order <- sequence_of_states(path)
  x <- control_start[order]
  y <- control_end[order]
  if (min(x,y)<=0) return(list(status="boundary composition"))
  if (x[1]<=y[1]) return(list(status="first species fails to decline"))
  if (x[3]>=y[3]) return(list(status="last species fails to increase"))
  first <- log(x[[1]]/y[[1]])
  difference <- function(second) chain(x,first,second,1)[1,2]-y[[2]]
  if (difference(1e4)>0) return(list(status="second rate out of range"))
  second <- uniroot(difference,c(0,1e4),tol=1e-13)$root
  fit <- list(path=path,first=first,second=second,status="fitted")
  stopifnot(max(abs(predict_steps(fit,control_start,1)[1, ]-control_end))<1e-7)
  fit
}

# A typed adult total supplies no M/H split. Solve for time using U alone.
# A crossing after 1 is an extrapolation. Record it separately from a lag.
time_for_total <- function(model,start,adult_total) {
  if (!is.finite(adult_total) || adult_total<=0 || adult_total>=100)
    stop("Inadmissible adult typed percentage ",adult_total)
  target <- 100-adult_total
  if (model$path=="gain") {
    if (target>start[["U"]] || model$first<=0) return(NA_real_)
    return(log(start[["U"]]/target)/model$first)
  }
  difference <- function(t) predict_steps(model,start,t)[1,"U"]-target
  if (difference(0)>1e-8) return(NA_real_)
  if (abs(difference(0))<1e-8) return(0)
  if (difference(1000)<0) return(NA_real_)
  uniroot(difference,c(0,1000),tol=1e-13)$root
}

# The same equations as a generator. Each column loses as much as the
# next one gains. Set 'return' rate to zero for the two-step test.
generator <- function(path,first,second,back=0) {
  rates <- if (path=="gain") c(first,second,back) else c(back,first,second)
  g <- matrix(0,3,3,dimnames=list(c("U","M","H"),c("U","M","H")))
  diag(g) <- -rates
  g[cbind(c(2,3,1),1:3)] <- rates
  stopifnot(all(colSums(g)==0))
  g
}

# Independently integrate dY/dt = G Y. A fourth-order Runge-Kutta step
# moves by at most 1/400 of the fastest individual rate's time scale.
integrate_states <- function(g,start,t) {
  steps <- max(1,ceiling(400*t*max(abs(g))))
  step <- t/steps
  y <- as.numeric(start)
  for (i in seq_len(steps)) {
    k1 <- g %*% y
    k2 <- g %*% (y+k1*step/2)
    k3 <- g %*% (y+k2*step/2)
    k4 <- g %*% (y+k3*step)
    y <- y + (k1+2*k2+2*k3+k4)*step/6
  }
  setNames(as.numeric(y),rownames(g))
}
