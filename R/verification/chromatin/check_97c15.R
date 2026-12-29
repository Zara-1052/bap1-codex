source("verification/chromatin/discussion/check_display.R")

source("shared/formats.R")
archive <- "verification/external/iterations/87u/profiles2"
receipt <- "verification/external/iterations/87u/releases2/final/curves.tsv"
measured <- function(name) as.data.table(read_parquet(file.path(archive,paste0(name,".parquet"))))
source_curve <- function(name) measured(name)[panel=="frank" & subset=="original" & mark=="ub" & zone=="shoulders"]
# The original assignment arrays are in the 87u unrounded replay.
# Match every one-based rank by position in the original site order.
ranks <- read_npz(file.path(archive,"deciles.npz"))
members <- read_source(file.path(tables,"distal_members.tsv.gz"))
stopifnot(!anyDuplicated(members,by=c("age","ac_hold","source_index")))
members[,assigned:=ranks[[paste("frank_original",age[1],ac_hold[1],sep="_")]]+1L,by=.(age,ac_hold)]
if (any(members$bin!=members$assigned)) {
  print(members[bin!=assigned][1])
  stop("Check site rank and mean tie")
}
print(members[,.(positions=.N,min_n=min(table(bin)),max_n=max(table(bin))),by=.(age,ac_hold)])
# The nested average over thousands of sites and rank shifts permits
# 2e-10 absolute error plus 1e-11 relative as in 87u. Check signs too.
s <- fresh("distal_splits")
l <- fresh("distal_libraries")
j <- c("age","ac_hold","bin")
compare_tables("97c15_libraries",l,source_curve("decile_libraries")[,names(l),with=FALSE],
    c(j,"sample"),"mean_cpm",atol=2e-10,rtol=1e-11)
compare_tables("97c15_splits",s,source_curve("deciles")[,names(s),with=FALSE],j,
     c("ctrl_cpm","mut_cpm","log_shift","shift_centered"),atol=2e-10,rtol=1e-11,
     thresholds=list(log_shift=0,shift_centered=0))
tails <- fresh("distal_tails")
fields <- c("age","ac_hold","n_sites","n_controls","n_ctl_hold","ctrl","mut","delta")
compare_tables("97c15_tails",tails[,..fields],source_curve("rank_contrasts")[lo==1 & hi==10,..fields],
      c("age","ac_hold"),c("ctrl","mut","delta"),atol=2e-10,rtol=1e-11,thresholds=list(delta=0))
d <- fresh("distal_curves")
old <- read_source("../reviews/synthesis_activity/results/figure_deciles.tsv")[panel=="frank" & mark=="ub" & zone=="shoulders"]
compare_tables("97c15_means",d[,.(age,bin,mean_shift)],old[,.(age,bin,mean_shift)],
    c("age","bin"),"mean_shift",atol=5.01e-12)
# Actual panel B coordinates, including both ends of the horizontal
# zero line. Retain 87u14's eleven-digit display before this check.
series <- rbindlist(lapply(c("P12","adult"),function(label) {
   split <- s[age==label][order(ac_hold,bin)]
   means <- d[age==label][order(bin)]
   data.table(x=c(split$bin,means$bin),y=c(as.numeric(sprintf("%.11g",split$shift_centered)),means$mean_shift))
}))
series <- rbind(series,data.table(x=0:1,y=0))
panel <- read_source(receipt)[startsWith(panel,"B")]
stopifnot(nrow(panel)==nrow(series),all(panel$bottom<=series$y & panel$top>=series$y))
compare_tables("97c15_plot",series[,row:=.I],panel[,.(row=.I,x,y)],"row","y",atol=2e-13)
cohort <- fresh("distal_cohort")
uses <- fresh("distal_samples")
stopifnot(all(tails$delta>0),nrow(uses[role=="test_ub",.N,by=sample][N>1])==10)
x <- fresh("distal_contrasts")
p <- "distal_contrasts.tsv"
q <- "distal_tails.tsv"
r <- "distal_cohort.tsv"
comment <- "Text averages within-library log contrasts. Plot uses log of within-genotype mean CPM. Both round alike."
cells <- list(
 claim("S10","Frank distal sites","84,977",unique(tails$n_sites),-1,q,"sites"),
 claim("S10","P12 difference","+0.34",x[age=="P12",mean_log_contrast],2,p,explanation=comment),
 claim("S10","adult difference","+0.59",x[age=="adult",mean_log_contrast],2,p,explanation=comment),
 claim("S10","first versus tenth","tenth",unique(tails$high),-1,q,"decile",target=10),
 claim("S10","inner boundary","1–3 kb",unique(tails$inner_exclusive)/1000,-1,q,"kb","Distance strictly above inner radius.",target=1),
 claim("S10","outer boundary","1–3 kb",unique(tails$outer_inclusive)/1000,-1,q,"kb","Includes outer radius.",target=3),
 claim("S10n2","highest rank group","decile",unique(tails$high),-1,q,"decile",target=10),
 claim("S10n3","P12 each mark per genotype","four",unique(cohort[age=="P12",libraries]),-1,r,"libraries",target=4),
 claim("S10n3","adult H2AK119ub per genotype","six",unique(cohort[age=="adult" & mark=="ub",libraries]),-1,r,"libraries",target=6),
 claim("S10n3","adult H3K27ac per genotype","five",unique(cohort[age=="adult" & mark=="ac",libraries]),-1,r,"libraries",target=5))
save_checks("97c15",do.call(rbind,cells))

