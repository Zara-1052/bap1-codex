# 29_residue/three_mark_inputs.R
# Keep the three measured changes separate from every outcome.
# H3K27me2 was not assayed in these animals. These data cannot
# determine the fate of individual methyl groups.
source("29_visibility/reference_models.R")
source("29_visibility/weighted_events.R")
residue_root <- "29_residue/tables"
joint_root <- "29_polycomb/tables"
measured_root <- file.path(joint_root,"connected")
matched_root <- file.path(joint_root,"four_groups/connected")
endpoint_root <- "29_raw/tables/precision"
residue_arms <- c("higher","lower")
periods <- c("initial","ub")
cuts <- list(sign=c(0,0),nominal=c(.25,.1),twice=c(.5,.2))
outcomes <- c("gain","loss","large_gain","new_site","above","below","uncertain",
               "untested","negative","positive","no_call")
matching <- c("ub_c","ub_d","ac_c","ac_d","atac_c","protein_body","cgi","gc","lnref","lntss",
              "hidden","window_ctrl","initial_rna")
extra_terms <- c("ub_control_raw","ub_response_raw","ac_control_raw","ac_response_raw")
label_indices <- function(i) paste(i,collapse=",")
mark_changes <- function(x,positions) {
  delta <- x[,2L,positions,drop=FALSE]-x[,1L,positions,drop=FALSE]
  Reduce("+",lapply(seq_along(positions),function(i)delta[,1L,i]))/length(positions)
}
# Strict thresholds. An exact tie at a negative or positive
# boundary never enters either group. Record everyone else as
# other, including sites with just one or two qualifying marks.
three_groups <- function(me1,tri,di,bound) {
  select <- me1 < -bound[1L] & tri < -bound[2L]
  fifelse(select & di>bound[2L],"higher",
          fifelse(select & di < -bound[2L],"lower","other"))
}
# Cross the four possible two-pair H3K27me1 assignments
# with every disjoint, sex-balanced two-pair K36 partition.
three_assignments <- function() {
  sets <- list()
  roles <- k36_roles()
  for (i in 1:2) for (j in 3:4) {
    m <- c(i,j)
    for (index in seq_along(roles)) {
      k <- roles[[index]]
      stopifnot(identical(sort(c(k$selected,k$control,k$checked)),1:6))
      sets[[length(sets)+1L]] <- list(me1=m,me1_hold=setdiff(1:4,m),
            di=k$selected,tri=k$control,k36_hold=k$checked)
    }
  }
  sets
}
assignment_key <- function(index,plan) {
  labels <- lapply(plan,label_indices)
  cbind(data.table(split=(index-1L)%/%36L,rotation=(index-1L)%%36L),as.data.table(labels))
}
# The two subtracted profiles are readouts only. They use a
# hypothetical component estimated from the H3K27me3 tracks.
split_measurements <- function(measured,plan) {
  d <- measured$signal
  q <- data.table(use_me1=mark_changes(d$m,plan$me1),held_me1=mark_changes(d$m,plan$me1_hold),
       use_k=mark_changes(d$k,plan$di),use_tri=mark_changes(d$k36me3,plan$tri),
       other_k=rowMeans(d$k[,1L,plan$tri]),held_k=mark_changes(d$k,plan$k36_hold),
       held_tri=mark_changes(d$k36me3,plan$k36_hold))
  for (name in names(measured$adjusted))
    q[,(paste0("held_",name)):=mark_changes(measured$adjusted[[name]],plan$k36_hold)]
  q
}
