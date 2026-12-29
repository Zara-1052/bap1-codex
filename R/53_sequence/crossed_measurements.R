# 53_sequence/crossed_measurements.R
# Independent pools provide the two sides of a covariance. The
# interpretation as a correction for measurement error assumes
# independent errors and common conditional expectations across sexes.
source("53_sequence/control_cells.R")
sequence_terms <- model_terms$common
linear_states <- c("t0","t1","h0","h1")
squares <- c("t0x2","t1x2","t0*t1")
all_second <- c(linear_states,squares,"h0x2","h1x2","t0*h0","t1*h1","h0*h1","t0*h1","t1*h0")
cubes <- c("t0x3","t1x3","t0x2*t1","t0*t1x2")
adjustments <- list(none=character(),P12="t0",adult="t1",linear=c("t0","t1"),
         quadratic=c("t0","t1",squares),cubic=c("t0","t1",squares,cubes),states=linear_states,
         states_and_total2=c(linear_states,squares),all_quadratic=all_second)
targets <- unlist(lapply(c("total","H","M"),function(mark) paste(mark,c("adult","P12","interaction"),sep="_")))
cross_fields <- c(sequence_terms,all_second,cubes,targets)

# T includes H. Remove the same-read H contribution when estimating
# T × H. Center the moment terms after the factorial adjustment.
factorial_states <- function(t,h,n) {
  stopifnot(min(n)>=3,all(t>=h-1e-9))
  tt <- t*(n*t-1)/(n-1)
  hh <- h*(n*h-1)/(n-1)
  th <- h*(n*t-1)/(n-1)
  ttt <- tt*(n*t-2)/(n-2)
  cbind(t=2*t-1,h=4*h-1,tt=6*tt-6*t+1,hh=16*hh-8*h+1,
        th=8*th-2*t-4*h+1,ttt=20*ttt-30*tt+12*t-1)
}
# Input columns are T, M, H, untyped and depth, repeated for each
# condition in one sex. Genotype effects are percentage points.
crossed_features <- function(y,z) {
  early <- factorial_states(y[,1]/100,y[,3]/100,y[,5])
  late <- factorial_states(y[,11]/100,y[,13]/100,y[,15])
  state <- cbind(early[,1],late[,1],early[,2],late[,2],early[,3],late[,3],early[,1]*late[,1],
            early[,4],late[,4],early[,5],late[,5],early[,2]*late[,2],
            early[,1]*late[,2],late[,1]*early[,2],early[,6],late[,6],early[,3]*late[,1],early[,1]*late[,3])
  changes <- lapply(c(1L,3L,2L),function(k) {
    young <- y[,5+k]-y[,k]
    adult <- y[,15+k]-y[,10+k]
    cbind(adult,young,adult-young)
  })
  result <- cbind(z,state,do.call(cbind,changes))
  colnames(result) <- cross_fields
  stopifnot(all(is.finite(result)))
  result
}
cross_moment <- function(x,y,region) {
  s <- rle(region)$lengths
  stopifnot(min(s)>=2,!is.unsorted(region))
  group <- rep(seq_along(s),s)
  centered <- function(x) x-(rowsum(x,group,reorder=FALSE)/s)[group, ,drop=FALSE]
  observed <- crossprod(centered(x)*(1/s[group]),centered(y))
  (observed+t(observed))/2
}
