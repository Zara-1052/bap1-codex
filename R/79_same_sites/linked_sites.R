# 79_same_sites/linked_sites.R
# Shared identifiers across the donor bridge, the 500 bp windows,
# the sampled dyads and the two adult strand assays.
source("58_evoc/paired_assays.R")
same_root <- "79_same_sites"
same_tables <- file.path(same_root,"tables")
same_bed <- file.path(same_root,"regions")
same_pairs <- c("M1","M2","F1","F2")
same_arms <- c("KR","Ac")
same_scores <- c("A","B","TM","D1","A21","TM21")
same_dna <- function() readRDS(file.path(same_tables,"window_dna.rds"))
same_panel <- function() readRDS(file.path(same_tables,"dyads.rds"))
screen_assignments <- function() read.delim(file.path(same_bed,"assignments.tsv"))
control_weights <- function() readRDS("55_regulatory/ordered/gain_quadratic_main_weights.rds")
read_grid <- function() readRDS("45_acquisition/tables/windows.rds")
# Zero-based site is the original row of the window. A CpG outside
# the window panel has NA and can still contribute to a background check.
grid_index <- function(panel,windows) {
  key <- function(x) match(x$chrom,autosomes)*1e9+x$start
  stopifnot(!anyDuplicated(key(windows)),!anyNA(key(windows)),!anyNA(key(panel)))
  site <- match(key(panel),key(windows))-1L
  stopifnot(all(panel$start==panel$pos0%/%500L*500L),!anyNA(site[panel$tail]))
  site
}
# KR means both gains. Ac means loss of acetylation. Keep the overlap
# until each comparison excludes it, so dual ownership remains visible.
marker_arms <- function(windows) {
  kr <- with(windows,k4_pool>=10 & k4_d>.5 & ring_pool>=10 & ring_d>.5)
  ac <- with(windows,ac_pool>=10 & ac_d< -.5)
  stopifnot(all(kr==windows$flag_both),all(ac==windows$flag_ac_loss))
  list(KR=kr & !ac,Ac=ac & !kr,both=kr & ac,neither=!kr & !ac)
}
# For an unweighted set return equal window mass for availability
# diagnostics only. The raw strand analysis instead gives equal CpG mass.
arm_weights <- function(windows,weight,job,mode,arm) {
  use <- windows[[paste0("gain",job$screen)]] & marker_arms(windows)[[arm]]
  if (mode=="raw") return(as.numeric(use)/sum(use))
  policy <- switch(mode,core="calibrated",common="full",stop("Unknown comparison ",mode))
  selected <- weight[weight$mode==mode & weight$model==policy &
     weight$early==job$early & weight$adult==job$adult &
     weight$test_sex==job$sex & weight$case==(arm=="KR"), ]
  index <- selected$site+1L
  stopifnot(!anyDuplicated(index),all(selected$weight>0),all(use[index]),
      all(selected$contrast=="KR_vs_Ac"),all(selected$direction=="gain"),
      abs(sum(selected$weight)-1)<1e-9)
  mass <- numeric(nrow(windows))
  mass[index] <- selected$weight
  mass
}
