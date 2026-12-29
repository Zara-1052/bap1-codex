# 44_valleys/held_out.R
# For a given pair of discovery halves, all evaluation values use the
# complementary P12 suffix and adult batch. Within each half the two
# pools are one female and one male. Effects are in percentage points.
held_dna <- function(x,early,late) {
  values <- list()
  for (mark in c("total","mc","hmc")) for (zone in c("core","flank")) {
    e <- paste(zone,"P12",mark,paste0("B",3L-early),sep="_")
    a <- paste(zone,"adult",mark,paste0("B",3L-late),sep="_")
    first <- x[[paste0(e,"_c")]]
    last <- x[[paste0(a,"_c")]]
    early_shift <- x[[paste0(e,"_d")]]
    late_shift <- x[[paste0(a,"_d")]]
    measures <- list(P12_ctrl=first,P12_mut=first+early_shift,adult_ctrl=last,adult_mut=last+late_shift,
       P12=early_shift,adult=late_shift,normal=last-first,mut_age=last+late_shift-first-early_shift,
       interaction=late_shift-early_shift)
    values[paste(zone,mark,names(measures),sep="_")] <- measures
  }
  as.data.frame(values)
}
control_regions <- function(assignments,early,late,cutoff,n) {
  rows <- function(source) {
    x <- assignments[assignments$source==source & assignments$cut==cutoff, ]
    x <- x[order(x$i), ]
    stopifnot(identical(x$i,seq_len(n)-1L))
    x
  }
  list(P12=rows(paste0("P12_",early)),adult=rows(paste0("adult_",late)))
}
# Membership and proximity answer different questions. The closest edge
# can be close to a summit either inside or outside the region.
low_strata <- function(map) {
  result <- list(all=list(all=rep(TRUE,nrow(map$P12))))
  for (region in c("low_region","umr","valley","canyon","long","dense_valley")) {
    first <- map$P12[[region]]>=0
    last <- map$adult[[region]]>=0
    groups <- list(early_only=first & !last,both=first & last,adult_only=!first & last,outside=!first & !last)
    stopifnot(all(Reduce("+",groups)==1L))
    if (region %in% c("valley","canyon","umr")) {
      for (age in c("P12","adult")) for (radius in c(500,2000)) {
        inside <- map[[age]][[region]]>=0
        near <- map[[age]][[paste0("edge_",region)]]<=radius
        flags <- list(edge=near,inner=near & inside,outer=near & !inside,inside=!near & inside)
        groups[paste(age,radius,names(flags),sep="_")] <- flags
      }
    }
    result[[region]] <- groups
  }
  result
}
