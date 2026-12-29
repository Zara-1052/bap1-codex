# 58_evoc/section_58p_timing_controls.R
# What should the timing diagnostics return on known trajectories?
# Unit: a simulated four-pool coordinate pair, a three-state dyad or a three-call outcome.
# Inputs: the specified PCG64 draws, 58l and 58n product formulas. No biological measurements.
# Outputs: tables/timing_identities.tsv and timing_multinomial.tsv.
# Working directory: research/R
# Rscript 58_evoc/section_58p_timing_controls.R

source("58_evoc/age_geometry.R")
source("58_evoc/timing_residual.R")
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(542870L)

# 1. Give each location its own time distortion. Alter y alone
# to create a known departure after checking each collinear case.
a <- array_from_file(rng$normal(size=reticulate::tuple(1000L,4L)))
b <- array_from_file(rng$normal(size=reticulate::tuple(1000L,4L)))
timing <- array_from_file(rng$uniform(-2,1,1000L))
checks <- list()
for (spec in c("adult","interaction","from_mutant")) {
  first <- if (spec=="from_mutant") 2 else 1
  interpolate <- function(k) {
    k[,4] <- k[,3]+timing*(k[,3]-k[,first])
    if (spec=="interaction") k[,4] <- k[,4]+k[,2]-k[,1]
    k
  }
  x <- interpolate(a)
  y <- interpolate(b)
  null <- timing_products(x,y,x,y,spec,TRUE)
  y[,4] <- y[,4]+.2*(x[,3]-x[,first])
  alt <- timing_products(x,y,x,y,spec,TRUE)
  checks[[spec]] <- data.frame(spec,n=nrow(null),null=max(abs(null[,"det"])),
                       alternative=max(abs(alt[,"det"]-.2*null[,"age_x"]^2)))
}

# 2. Allow a different multiplier on each simulated gap as well.
# The same multiplier must preserve the relative T and H gaps.
rng <- np$random$default_rng(27408L)
q <- array_from_file(rng$uniform(.45,.7,reticulate::tuple(8000L,3L,2L,4L)))
q[,,,3] <- array_from_file(rng$uniform(.09,.28,reticulate::tuple(8000L,3L,2L)))
progress <- as.vector(array_from_file(rng$uniform(.1,.9,8000L)))
multiplier <- as.vector(array_from_file(rng$uniform(.3,1,8000L)))
expected <- q[,1,,]+progress*(q[,2,,]-q[,1,,])
mean_signal <- (expected[,1,]+expected[,2,])/2
for (j in 1:2) q[,3,j,] <- multiplier*expected[,j,]+(1-multiplier)*mean_signal
residual <- timing_residual(q,NULL,"raw")
tests <- do.call(rbind,checks)
stopifnot(max(tests$null,tests$alternative)<1e-9,max(abs(residual[,3]))<1e-7)
tests <- rbind(tests,data.frame(spec="local_multiplier",n=nrow(q),
                              null=max(abs(residual[,3])),alternative=NA_real_))
print(tests)
write_precise(tests,file.path(evoc_tables,"timing_identities.tsv"))

# 3. Enumerate all three-read sequences. H is a subset of T.
# The finite-sample correction recovers both TH and T squared.
t <- .67
h <- .35
observations <- as.matrix(expand.grid(rep(list(0:2),3L)))
mass <- apply(observations,1,function(row) prod(c(1-t,t-h,h)[row+1]))
f <- rowMeans(observations>0)
g <- rowMeans(observations==2)
summary <- data.frame(product=c("TH","TT"),expected=c(t*h,t*t),
            corrected=c(sum(mass*(f*g-g*(1-f)/2)),sum(mass*(f*f-f*(1-f)/2))))
print(summary)
stopifnot(max(abs(summary$corrected-summary$expected))<1e-10)
write_precise(summary,file.path(evoc_tables,"timing_multinomial.tsv"))
cat("All 27 ordered three-read cases checked in",evoc_tables,"\n")
