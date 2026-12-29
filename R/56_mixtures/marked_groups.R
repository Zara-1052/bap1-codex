# 56_mixtures/marked_groups.R
# Rebuild the four possibilities directly from log2 mark responses.
# This also labels windows that the main comparison excluded from both arms.
source("56_mixtures/window_inputs.R")
gain_classes <- function(w,screen) {
  gain <- w[[paste0("gain",screen)]]
  k <- w$k4_d>.5 & w$k4_pool>=10
  ring <- w$ring_d>.5 & w$ring_pool>=10
  ac <- w$ac_d< -.5 & w$ac_pool>=10
  double <- k & ring
  stopifnot(all(double==w$flag_both),all(ac==w$flag_ac_loss))
  classes <- cbind(K4_RING=gain & double & !ac,ac_loss=gain & ac & !double,
               both_criteria=gain & double & ac,neither=gain & !double & !ac)
  stopifnot(all(rowSums(classes)==gain))
  classes
}
# The sample offset is zero-based in the roster and one-based for
# indexing matrices here. Use sex and batch to check the held-out pairs.
gain_roles <- function(screen,roster) {
  early <- 3L-as.integer(substr(screen,1,1))
  late <- 3L-as.integer(substr(screen,2,2))
  ids <- rbind(c(early,early+2L),c(early+4L,early+6L),c(late+8L,late+10L),c(late+12L,late+14L))
  stopifnot(all(roster$offset==0:15),all(roster$stage[ids[1:2,]]=="P12"),
    all(roster$batch[ids[3:4,]]==late),all(roster$condition[ids[c(1,3),]]=="control"),
    all(roster$condition[ids[c(2,4),]]=="mutant"),
    all(roster$sex[ids[,1]]=="female"),all(roster$sex[ids[,2]]=="male"),
    all(ids==pair_roles(screen,roster)$test))
  ids
}
# Recover the assay means by grouped row identifiers, restricting
# each measurement to the same observed sites before summarizing.
regroup_amounts <- function(tiles,level,labels) {
  x <- cbind(tiles$lab,level[,labels,drop=FALSE])
  keep <- complete.cases(x)
  selected <- data.table::as.data.table(x[keep,,drop=FALSE])
  selected$window <- tiles$sites$window[keep]
  estimates <- selected[,lapply(.SD,mean),by=window]
  window <- estimates$window
  means <- as.matrix(estimates[,setdiff(names(estimates),"window"),with=FALSE])
  stopifnot(!anyDuplicated(window),all(is.finite(means)))
  values <- lapply(age_screens,function(screen) {
    arms <- gain_classes(tiles$windows,screen)[window,]
    k <- gain_roles(screen,tiles$roster)
    kr <- colMeans(means[arms[,"K4_RING"],,drop=FALSE])
    ac <- colMeans(means[arms[,"ac_loss"],,drop=FALSE])
    groups <- function(amount) rowMeans(matrix(amount[k],4,2))
    a <- groups(kr)
    b <- groups(ac)
    c(adult=(a[4]-a[3])-(b[4]-b[3]),(kr-ac)[labels])
  })
  list(values=colMeans(do.call(rbind,values)),site=which(keep),window=window)
}
