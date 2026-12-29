# shared/spatial_totals.R
# Recover thousandths from the common-CpG window means of chapter 03.
# Each row has the same CpG denominator in every library. Use zero for
# the empty sum while keeping the corresponding fraction unobserved.
site_totals <- function(directory, window, pools) {
  x <- readRDS(file.path(directory, paste0(window,".rds")))
  stopifnot(all(x$index_anchor == seq_len(nrow(x)) - 1L))
  by_mark <- function(mark) {
    v <- as.matrix(x[paste0(pools$sample_id,"_",mark)])
    colnames(v) <- pools$sample_id
    stopifnot(all(rowSums(is.na(v)) == nrow(pools) * (x$ncg == 0)))
    v[x$ncg == 0, ] <- 0
    milli <- v * x$ncg * 1000
    if (max(abs(milli - round(milli))) >= .2) {
      bad <- which(abs(milli - round(milli)) >= .2, arr.ind = TRUE)[1, ]
      stop(window, " row ", bad[1], " ", colnames(v)[bad[2]], " off the assay grid")
    }
    round(milli)
  }
  list(n = x$ncg, mc = by_mark("mc"), hmc = by_mark("hmc"))
}

# Difference of nested windows. Subtraction is exact for integer totals.
# Paired sites have at least one common CpG in both disjoint regions.
paired_dna <- function(directory, pools) {
  core <- site_totals(directory, "core", pools)
  near <- site_totals(directory, "near", pools)
  local <- site_totals(directory, "local", pools)
  flank <- Map("-", local, near)
  stopifnot(min(flank$n) >= 0, min(flank$mc) >= 0, min(flank$hmc) >= 0)
  percentage <- function(totals) {
    denominator <- ifelse(totals$n > 0, totals$n, NA_real_)
    mc <- totals$mc / denominator / 10
    hmc <- totals$hmc / denominator / 10
    list(mc = mc, hmc = hmc, sum = mc + hmc)
  }
  center <- percentage(core)
  arms <- percentage(flank)
  paired <- core$n > 0 & flank$n > 0
  list(n_core = core$n, n_flank = flank$n, paired = paired,
       core = center, flank = arms, core_minus_flank = Map("-", center, arms))
}
