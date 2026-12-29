# 41_development/developmental_sets.R
# Each pair contains one-based indices in the original external table.
# Uncertain or static labels may define a restriction. Only early and late
# calls on the comparison axis can enter the numerator or denominator.
developmental_sets <- function(sites, panel) {
  distal <- sites$clean & sites$distal
  proximal <- sites$clean & !sites$distal
  no_ctcf <- distal & !sites$ctcf & !sites$ctcf_motif
  ac <- sites$ac_class
  dhs <- sites$dhs_class
  zic <- sites$zic_class
  pair <- function(eligible, label) {
    list(early = which(eligible & label == "Early"), late = which(eligible & label == "Late"))
  }
  if (panel == "zic") {
    pairs <- list(
      Zic = pair(distal, zic),
      Zic_proximal = pair(proximal, zic),
      Zic_noCTCF = pair(no_ctcf, zic),
      Zic_noDHSchange = pair(distal & dhs == "Static", zic),
      Zic_noACchange = pair(distal & ac == "Static", zic),
      Zic_sameAC = pair(distal & ac == zic, zic),
      AC_noZicChange = pair(distal & zic == "Static", ac))
  } else {
    stopifnot(panel == "frank")
    culture <- sites$culture_class
    pairs <- list(
      AC = pair(distal, ac),
      AC_proximal = pair(proximal, ac),
      AC_noCTCF = pair(no_ctcf, ac),
      AC_noZic = pair(distal & sites$no_zic, ac),
      AC_bothZic = pair(distal & zic == "Both", ac),
      AC_bothDHS = pair(distal & dhs == "Both", ac),
      AC_bothDHSnoZic = pair(distal & dhs == "Both" & sites$no_zic, ac),
      AC_bothCulture = pair(distal & culture == "Both", ac),
      AC_bothDHS_noCTCF = pair(no_ctcf & dhs == "Both", ac),
      AC_sameDHS = pair(distal & dhs == ac, ac),
      AC_isolated = pair(distal & sites$isolated, ac),
      DHS = pair(distal, dhs),
      DHS_neitherAC = pair(distal & ac == "Neither", dhs),
      DHS_bothAC = pair(distal & ac == "Both", dhs),
      DHS_culture = pair(distal, culture),
      DHS_sameCulture = pair(distal & culture == dhs, dhs),
      DHS_summits = pair(distal, sites$summit_class),
      Zic = pair(distal, zic),
      Zic_bothDHS = pair(distal & dhs == "Both", zic),
      Zic_sameAC = pair(distal & ac == zic, zic),
      Zic_neitherAC = pair(distal & ac == "Neither", zic))
  }
  sizes <- t(vapply(pairs, lengths, c(early = 0L, late = 0L)))
  enough <- sizes[, "early"] >= 30 & sizes[, "late"] >= 30
  if (any(!enough)) print(sizes[!enough, , drop = FALSE])
  pairs[enough]
}
