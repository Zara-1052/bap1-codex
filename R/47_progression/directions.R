# 47_progression/directions.R
# The symbols follow the order of 5mCG then 5hmCG. Both effects are
# mutant minus control, in points. The residual category includes ties.
joint_sign <- function(mc,hmc,threshold=0) {
  stopifnot(all(is.finite(mc)),all(is.finite(hmc)))
  dplyr::case_when(
    mc< -threshold & hmc>threshold ~ "M-H+",
    mc>threshold & hmc< -threshold ~ "M+H-",
    mc< -threshold & hmc< -threshold ~ "M-H-",
    mc>threshold & hmc>threshold ~ "M+H+",
    TRUE ~ "zero")
}
