# 58_evoc/age_geometry.R
source("58_evoc/paired_assays.R")
source("57_em/outside_profiles.R")
# F is the higher-scoring side. With an external reference
# measurement, F is the side with the higher measured total.
timing_directions <- function(design,registry) {
  choices <- side_definitions(design)
  choices$all <- NULL
  outside <- outside_profiles(registry)
  for (key in c("seven_weeks","nanopore")) {
    d <- outside[[key]][,1]-outside[[key]][,2]
    choices[[key]] <- list(keep=is.finite(d) & abs(d)>=10,reverse=d<0)
  }
  choices
}
# Return the four pool observations in the same order for each axis.
state_axes <- function(y,sign) {
  states <- list()
  for (label in c("T","M","H")) {
    plus <- y[,,1,label]
    minus <- y[,,2,label]
    average <- (plus+minus)/2
    gap <- (plus-minus)*sign
    states[[paste0(label,"_mean")]] <- average
    states[[paste0(label,"_gap")]] <- gap
    states[[paste0(label,"_F")]] <- average+gap/2
    states[[paste0(label,"_O")]] <- average-gap/2
  }
  states
}
# A separate time displacement is allowed at each dyad. For a
# straight path in (x,y) it must be the same for the two axes.
timing_products <- function(x,y,other_x,other_y,spec,same) {
  start <- if (spec=="from_mutant") 2L else 1L
  a <- x[,3]-x[,start]
  b <- y[,3]-y[,start]
  u <- other_x[,4]-other_x[,3]
  v <- other_y[,4]-other_y[,3]
  if (spec=="interaction") {
    u <- u-(other_x[,2]-other_x[,1])
    v <- v-(other_y[,2]-other_y[,1])
  }
  determinant <- a*v-b*u
  if (same) {
    # The apparent same-sample product cancels exactly.
    wedge <- function(i,j) x[,i]*y[,j]-y[,i]*x[,j]
    expanded <- if (spec=="interaction") wedge(3,4)-wedge(3,2)-wedge(1,4)+wedge(1,2) else
                     wedge(3,4)-wedge(start,4)+wedge(start,3)
    stopifnot(max(abs(determinant-expanded))<1e-8)
  }
  cbind(A=a*v,B=b*u,det=determinant,age_x=a,age_y=b,effect_x=u,effect_y=v,
        end_x=other_x[,4],end_y=other_y[,4])
}
