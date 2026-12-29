source("verification/chromatin/discussion/check_display.R")

src <- "../reviews/opus_audit/fix_rerun/results"
original <- function(name) read_source(file.path(src,paste0(name,".tsv")))
n <- fresh("pair_counts")
totals <- n[,.(bam,rows_old=historical,rows_new=read1,q30_old=historical_q30,q30_new=read1_q30,
                 ratio_rows=retained/100,tlen_pos_new=historical)]
reference <- original("fragments_validation")
compare_printed("97c13_fragments",totals,reference[,names(totals),with=FALSE],"bam","%.6f","ratio_rows")
x <- fresh("age_splits")
label <- "canonical_ubUp_acDown"
fields <- c("ub_sel","ac_sel")
old <- original("heldout_groups_compare")[group==label]
effects <- x[,.(ub_sel,ac_sel,n_old=n,n_new=n,adult_ub_heldout_old=adult_ub,adult_ub_heldout_new=adult_ub,
     adult_ac_heldout_old=adult_ac,adult_ac_heldout_new=adult_ac,
     p12_ub_old=old_ub,p12_ub_new=new_ub,p12_ac_old=old_ac,p12_ac_new=new_ac)]
compare_printed("97c13_old",effects,old[,names(effects),with=FALSE],fields,"%.6f",exact=c("n_old","n_new"))
new <- read_source("../investigations/temporal_order/results/heldout_groups.tsv")[group==label]
a <- x[,.(ub_sel,ac_sel,n,adult_ub_heldout=adult_ub,adult_ac_heldout=adult_ac,p12_ub=new_ub,p12_ac=new_ac)]
# Date, site and split reductions involve up to 4,751 log2 values.
# Allow 1e-12 for summation order on the full-precision release.
compare_tables("97c13_current",a,new[,names(a),with=FALSE],fields,
    c("adult_ub_heldout","adult_ac_heldout","p12_ub","p12_ac"),atol=1e-12)
anchor <- n[sample=="H2AK119ubEarlyCtrl2"]
d <- fresh("age_fraction")
p <- "age_fraction.tsv"
q <- "pair_counts.tsv"
notes <- "Proper autosomal fragments with span below 65,535 bp before MAPQ filtering. Counts on all chromosomes differ."
records <- list(
 claim("S22","library count","32",nrow(n),-1,q,"libraries"),
 claim("S22","old P12 control 2","7,572,614",anchor$historical,-1,q,"fragments",notes),
 claim("S22","corrected P12 control 2","15,140,945",anchor$read1,-1,q,"fragments",notes),
 claim("S22","old P12 mean","+0.457",d$old_ub,3,p),
 claim("S22","corrected P12 mean","+0.450",d$new_ub,3,p),
 claim("S22","original adult held-out mean","+1.001",d$adult_ub,3,p),
 claim("S22","corrected adult held-out mean","+1.001",d$adult_ub,3,p),
 claim("S22","original relative effect","46%",d$ub_old,0,p,"percent"),
 claim("S22","corrected relative effect","45%",d$ub_new,0,p,"percent"),
 claim("S22n2","library count","32",nrow(n),-1,q,"libraries"),
 claim("S22n2","minimum retained","49.73",min(n$retained),2,q,"percent"),
 claim("S22n2","maximum retained","50.22%",max(n$retained),2,q,"percent"),
 claim("S22n3","minimum group size","3,052",d$low,-1,p,"sites"),
 claim("S22n3","maximum group size","4,751",d$high,-1,p,"sites"),
 claim("S22n4","corrected relative effect","45%",d$ub_new,0,p,"percent"),
 claim("A5","mean membership","3,650",d$elements,0,p,"sites",
      "Approximate value. The mean of 36 splits rounds to 3,650 at tens precision."),
 claim("A5","H2AK119ub relative effect","45%",d$ub_new,0,p,"percent"),
 claim("A5","H3K27ac relative effect","33.5%",d$ac_new,1,p,"percent"))
save_checks("97c13",do.call(rbind,records))

