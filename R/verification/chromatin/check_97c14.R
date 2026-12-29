source("verification/chromatin/discussion/check_display.R")

x <- fresh("panel_d")[,.(q=decile-1L,ub,ac)]
y <- read_source("../investigations/ub_composition/results/figure_panelD.tsv")
# Apply 22h's allowance of 2e-11 for the nested CPM and log means.
compare_tables("97c14_panel",x,y,"q",c("ub","ac"),atol=2e-11,thresholds=list(ub=0,ac=0))
splits <- fresh("activity_splits")[,.(q=decile-1L,date,ub,ac)]
held <- read_source("../investigations/temporal_order/results/level_strata.tsv")[stratifier=="ctrl_ac_level_onedate"]
held[,date:=sub(".*ac:","",split)]
z <- held[,.(ub=mean(ub_eff_heldout),ac=mean(ac_eff)),by=.(q,date)]
compare_tables("97c14_splits",splits,z,c("q","date"),c("ub","ac"),atol=2e-11)
members <- read_source(file.path(tables,"activity_members.tsv.gz"))
assignments <- read_source("22_ubiquitin/tables/temporal/decile_assignments.tsv.gz")
strata <- assignments[stratifier=="ctrl_ac_level_onedate",.(id,date=sub(".*ac:","",split),decile=q+1L)]
stopifnot(nrow(strata)==2*nrow(members))
compare_tables("97c14_ranks",members[,.(id,date,decile)],unique(strata),c("id","date"))
p <- "panel_d.tsv"
comment <- "The endpoints rise. Decile 6 is 0.0021 below decile 5."
cells <- list(
 claim("A4","lowest acetylation decile","+0.08",x[q==0,ub],2,p,explanation=comment),
 claim("A4","highest acetylation decile","+0.46",x[q==9,ub],2,p))
save_checks("97c14",do.call(rbind,cells))

