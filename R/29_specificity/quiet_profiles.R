# 29_specificity/quiet_profiles.R
# Keep changes in mean intensity and mean of individual log
# intensities separate. The two quantities can differ in sign.
source("29_specificity/reference_panels.R")
source("29_coding/block_measurements.R")
summarize_tracks <- function(d) {
  additions <- list()
  for (mark in primary_marks) {
    a <- lab_values(d,mark,"ctrl")
    b <- lab_values(d,mark,"mut")
    columns <- list(rowMeans(a),rowMeans(b),rowMeans(b)-rowMeans(a),
                    rowMeans(historical_log(b+1))-rowMeans(historical_log(a+1)))
    for (i in 1:4) additions[[paste0(mark,c("_c","_m","_d","_logd")[i])]] <- columns[[i]]
  }
  cbind(d,as.data.table(additions))
}
# The first two and last two H3K27me3 libraries are disjoint.
# Use one half for selection and the other for the plotted mean.
half_indices <- function(start) list(select=start+1:2,test=(2L-start)+1:2)
