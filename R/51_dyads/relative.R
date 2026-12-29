# 51_dyads/relative.R
# Each direction places the reference first and the tested state second.
comparisons <- list(P12=list(1:4,5:8),adult=list(9:12,13:16),
                    control_age=list(1:4,9:12),mutant_age=list(5:8,13:16))
get_all_moments <- function(file) {
  m <- readRDS(file)
  Filter(function(x) x$header$series=="all",m)
}
paired_windows <- function(sets) {
  x <- Filter(function(x) x$header$window!="body",sets)
  names <- vapply(x,function(d) d$header$panel,"")
  lapply(split(x,names),function(y) setNames(y,vapply(y,function(d) d$header$window,"")))
}

# For a pair of sets of libraries extract four cross-products, averaged
# over their Cartesian product. Keep each chromosome omission separately.
paired_odds <- function(G,first,second) {
  stopifnot(!length(intersect(first,second)))
  term <- function(a,b) {
    z <- G[2L*first-1L+a,2L*second-1L+b,,drop=FALSE]
    colMeans(matrix(z,nrow=length(first)*length(second)))
  }
  MH <- term(0,1)
  HM <- term(1,0)
  HH <- term(1,1)
  MM <- term(0,0)
  stopifnot(min(MH,HM,HH,MM)>0)
  SS <- MH+HM+HH+MM
  cbind(logOR=log2(MH/HM),weighted_logOR=log2((MH+HH)*(MH+MM)/((HM+HH)*(HM+MM))),
        share=100*(MH-HM)/SS,MH,HM,HH,MM,SS)
}
