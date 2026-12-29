# 89_kinetics/window_sets.R
# Chapters 45a, f and h provide the DNA, annotation and chromatin by tile.
source("45_acquisition/chromatin_groups.R")

# Screen two P12 and two adult controls. Only controls from the reserved
# assignment will enter the model. Keep the signs for DNA and 5hmCG separate.
age_screen <- function(tiles, roles) {
  screen <- roles$screen - 1L
  total <- as.matrix(tiles[paste0("total", screen)])
  hmc <- as.matrix(tiles[paste0("hmc", screen)])
  difference <- function(x) (x[,3] + x[,4] - x[,1] - x[,2]) / 2
  # The two-column pandas mean used to select adult bins retained the
  # float32 input type. The signed change above used doubles. Preserve both
  # values because a mean just below a boundary may round up to that boundary.
  adult_mean <- (total[,3] + total[,4]) / 2
  data.frame(delta_total=difference(total),delta_h=difference(hmc),
             adult_mean=adult_mean,adult_total=float32(adult_mean))
}

# Use adult control and mutant 1 kb signal from 45h. A gain requires a
# log2 ratio above 0.5 and ≥10 pooled fragments. The middle category
# includes low-depth windows. DiffBind calls refer to overlap with full
# tested peaks, independently of the continuous signal criterion.
chromatin_filters <- function(x) {
  k4 <- increase(x, "k4")
  ring <- increase(x, "ring")
  ac <- increase(x, "ac")
  atac <- increase(x, "atac")
  less_ac <- x$ac_d < -.5 & x$ac_pool >= 10
  list(ac_up = ac, ac_down = less_ac, ac_middle = !ac & !less_ac,
       atac_up = atac, atac_down = x$atac_d < -.5 & x$atac_pool >= 10,
       k4_and_ring = k4 & ring, k4_without_ring = k4 & !ring,
       ring_without_k4 = ring & !k4, neither = !k4 & !ring, k4_atac = k4 & atac,
       atac_call_up = x$atac_gain, atac_call_down = x$atac_loss,
       ub_call_up = x$ub_gain, ring_call_up = x$ring_gain,
       no_ub_ring = !x$ub_tested & !x$ring_tested, distal = x$distal)
}

# Return the members of one developmental direction in genomic order.
# Only the width and threshold series vary the 20 point definition.
# An adult value of exactly 100 is excluded from the ten [k,k+10) bins.
age_sets <- function(x, screen, direction, marks) {
  change <- switch(direction, gain = screen$delta_total, loss = -screen$delta_total)
  groups <- list()
  for (cut in seq(10,40,5)) {
    groups[[paste0("at_least_",cut)]] <- which(change >= cut)
    upper <- if (cut == 40) 101 else cut + 5
    groups[[paste0("band_",cut)]] <- which(change >= cut & change < upper)
  }
  h <- screen$delta_h
  filters <- c(marks, list(h_up = h >= 5, h_down = h <= -5, h_stable = abs(h) < 5,
       h_increase = h > 0, h_decrease = h <= 0,
       n10 = x$n >= 10, n5_all = x$n5 == x$n,
       no_mask = x$visible == 500 & x$masked_cg == 0))
  all_twenty <- change >= 20
  for (key in names(filters)) {
    if (anyNA(filters[[key]])) stop("Missing membership in ", key)
    groups[[key]] <- which(all_twenty & filters[[key]])
  }
  for (lower in seq(0,90,10)) {
    level <- screen$adult_total
    groups[[paste0("adult_",lower)]] <- which(all_twenty & level >= lower & level < lower + 10)
  }
  groups
}

# A separate question starts with DiffBind calls and imposes no developmental
# threshold. Choose direction only after measuring the control age contrast.
peak_sets <- function(x) {
  list(atac_gain = which(x$atac_gain), atac_loss = which(x$atac_loss),
       ub_gain = which(x$ub_gain), ring_gain = which(x$ring_gain))
}

# Return the five window measurements for each held-out library. The
# denominator of the depth field is the number of common CpGs in that tile.
window_chemistry <- function(x, offsets) {
  values <- function(mark) {
    mat <- as.matrix(x[paste0(mark,offsets)])
    colnames(mat) <- as.character(offsets)
    mat
  }
  m <- values("mc")
  h <- values("hmc")
  total <- values("total")
  unknown <- total - m - h
  depth <- values("cov") / x$n
  # Independently stored float32 percentages can differ by a few ulps.
  # Preserve any small signed remainder for the model sensitivity.
  bad <- which(!is.finite(unknown) | unknown <= -2e-5 | depth < 1, arr.ind=TRUE)
  if (nrow(bad)) {
    print(x[bad[1,1],c("chrom","start","n")])
    stop("Invalid composition or depth at offset ",offsets[bad[1,2]])
  }
  list(mc=m, hmc=h, total=total, unresolved=unknown, mean_depth=depth)
}
