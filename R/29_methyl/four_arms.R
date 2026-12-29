# 29_methyl/four_arms.R
# An arm always has unit mass. M denotes H3K27me1. K denotes
# H3K36me2. Low and high refer to mutant minus control.
source("29_polycomb/four_groups.R")
source("29_polycomb/cross_design.R")
source("shared/precision.R")
source("shared/measurements.R")
methyl_root <- "29_methyl/tables"
group_root <- "29_polycomb/tables/four_groups/connected"
fixed_root <- "29_polycomb/tables/methyl/connected"
four_arms <- c("lowM_lowK","lowM_highK","highM_lowK","highM_highK")
pair_terms <- list(M=c("selected_m","selected_m_sq"),K=c("selected_k","selected_k_sq"))
four_plan <- function() {
  columns <- c("choose_m","choose_k","baseline_k_ids","verify_k")
  fread(file.path(group_root,"plan.tsv"),dec=".",colClasses=list(character=columns))
}
four_panel <- function(population) {
  x <- readRDS(file.path(group_root,paste0(population,".rds")))
  stopifnot(identical(x$arms,four_arms),!anyDuplicated(x$d$landmark))
  x
}
arm_weights <- function(tab,landmarks) {
  w <- as.matrix(tab[,..four_arms])
  stopifnot(identical(tab$landmark,landmarks),min(w)>=0,max(abs(colSums(w)-1))<1e-9)
  rownames(w) <- landmarks
  w
}
# This earlier comparison selects me1 using two animals in
# each genotype from one age. Its baseline reuses controls.
by_collection <- function(panel,plan,age,cut) {
  use <- if (age=="P63") 1:2 else 3:4
  held <- setdiff(1:4,use)
  pick <- pair_ids(plan$choose_k)
  base <- pair_ids(plan$baseline_k_ids)
  confirm <- pair_ids(plan$verify_k)
  stopifnot(identical(sort(c(pick,base,confirm)),1:6))
  m <- panel$m
  k <- panel$k
  x <- copy(panel$d)
  x[,baseline_m:=rowMeans(m[,1L,use])]
  x[,selected_m:=rowMeans(m[,2L,use]-m[,1L,use])]
  x[,checked_m:=rowMeans(m[,2L,held]-m[,1L,held])]
  x[,held_control_m:=rowMeans(m[,1L,held])]
  x[,baseline_k:=rowMeans(k[,1L,base])]
  x[,selected_k:=rowMeans(k[,2L,pick]-k[,1L,pick])]
  x[,checked_k:=rowMeans(k[,2L,confirm]-k[,1L,confirm])]
  x[,held_control_k:=rowMeans(k[,1L,confirm])]
  x[,selected_m_sq:=selected_m^2]
  x[,selected_k_sq:=selected_k^2]
  a <- if (cut=="median") median(x$selected_m) else 0
  b <- if (cut=="median") median(x$selected_k) else 0
  x[,group:=2L*(selected_m>a)+(selected_k>b)]
  list(data=x,key=plan[,.(assignment=age,split=fold,cut_m=a,cut_k=b,
       assign_k=choose_k,baseline_k_ids,verify_k)])
}
# Terms taken directly from plotting tracks or GC percentage
# had single precision when transformed in this earlier design.
second_moments <- function(x) {
  single <- c("ub_c","ub_d","ac_c","ac_d","atac_c","gc")
  extras <- c(single,"hidden","initial_rna","baseline_k","baseline_m")
  for (id in extras) {
    value <- x[[id]]^2
    if (id %in% single) value <- float32(value)
    x[,(paste0(id,"_sq")):=value]
  }
  x[,ac_by_ub:=float32(ac_d*ub_d)]
  c(paste0(extras,"_sq"),"ac_by_ub")
}
