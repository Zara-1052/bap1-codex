# Rscript verification/external/check_53_factorial.R
# Exhaustive outcome and simulation checks from test_moments.py.
# The count simulation draws use PCG64 in source order, including both
# observation sets. Compare the displayed fitted coefficients as well.
source("53_sequence/crossed_measurements.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
probabilities <- rbind(c(.45,.22,.33),c(.1,.05,.85),c(.98,.02,0),c(0,0,1),c(0,1,0),c(.65,.28,.07))
evidence <- list()
for (den in c(3,4,7,13)) for (i in 1:6) {
  v <- probabilities[i, ]
  outcomes <- subset(expand.grid(m=0:den,h=0:den),m+h<=den)
  p <- mapply(function(a,b) dmultinom(c(a,b,den-a-b),prob=v),outcomes$m,outcomes$h)
  measured <- factorial_states((outcomes$m+outcomes$h)/den,outcomes$h/den,den)
  t <- 1-v[3]
  h <- v[2]
  expected <- c(2*t-1,4*h-1,6*t*t-6*t+1,16*h*h-8*h+1,(2*t-1)*(4*h-1),
                   20*t^3-30*t^2+12*t-1)
  observed <- as.vector(crossprod(p,measured))
  stopifnot(max(abs(expected-observed))<=1e-10)
  evidence[[length(evidence)+1L]] <- data.frame(den,i,term=colnames(measured),expected,observed,
                                               absolute=abs(expected-observed))
}
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(927162L)
region <- rep(seq_len(70000L),each=6L)
n <- length(region)
a <- array_from_file(rng$normal(size=reticulate::tuple(n,2L)))
normal <- .5+.15*tanh(a[,1])+.15*array_from_file(rng$uniform(-1,1,n))
response <- .055*tanh(a[,1])+.35*(normal-.5)+.10*(normal-.5)^2
treatment <- normal+response
stopifnot(min(treatment)>0,max(treatment)<1)
observation <- function() {
  y <- array_from_file(rng$binomial(7L,normal))/7
  z <- array_from_file(rng$binomial(7L,treatment))/7
  features <- factorial_states(y,.3*y,7)
  cbind(tanh(a[,1]),a[,2],features[,1],features[,3],z-y)
}
f <- observation()
m <- observation()
beta <- function(cov) solve(cov[1:4,1:4],cov[1:4,5])
crossed <- beta(cross_moment(f,m,region))
reused <- beta(cross_moment(f,f,region))
truth <- c(.055,0,.175,.10/6)
stopifnot(max(abs(crossed-truth))<=.015,reused[1]>2*truth[1])
direct <- matrix(0,5,5)
for (j in 0:99) {
  i <- j*6L+1:6
  for (k in i) direct <- direct+outer(f[k, ]-colMeans(f[i, ]),m[k, ]-colMeans(m[i, ]))/6
}
stopifnot(max(abs((direct+t(direct))/2-cross_moment(f[1:600, ],m[1:600, ],region[1:600])))<=1e-12)
original <- c(.0536672876,.00000772430526,.178795480,.0253100352)
same <- c(.219541135,.0000235915038,-.374893278,.00198074812)
print(cbind(truth,crossed,reused))
write_precise(data.frame(truth,crossed,reused,original,same),"verification/external/53_simulation.tsv")
write_precise(dplyr::bind_rows(evidence),"verification/external/53_factorial.tsv")
stopifnot(max(abs(crossed-original),abs(reused-same))<=5.1e-10)
