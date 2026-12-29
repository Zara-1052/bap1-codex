source("verification/chromatin/discussion/check_display.R")

source("shared/formats.R")
archive <- "verification/external/iterations/87u/profiles2"
old <- function(name) as.data.table(read_parquet(file.path(archive,paste0(name,".parquet"))))
f <- fresh("dampening_frank")[version=="reported"]
h <- read_source("../reviews/opus_audit/astra_timing/results/compression.tsv")[estimator=="RoM"]
summary <- f[,.(estimator="RoM",ctrl_P12=ctrl[age=="P12"],ctrl_adult=ctrl[age=="adult"],
    effect_P12=effect[age=="P12"],effect_adult=effect[age=="adult"],
    observed_interaction=effect[age=="adult"]-effect[age=="P12"],kappa_P12=kappa[age=="P12"],
    kappa_adult=kappa[age=="adult"],interaction_if_common_kappa=predicted[age=="adult"]-predicted[age=="P12"])]
compare_printed("97c16_frank",summary,h[,names(summary),with=FALSE],"estimator","%.6g")
a <- fresh("dampening_libraries")
s <- fresh("dampening_changes")
u <- fresh("dampening_bounds")
l <- melt(a[,!"observed"],id.vars=c("mark","sample","date","genotype"),
     variable.name="group",value.name="log2_cpm",variable.factor=FALSE)
l[,group:=ifelse(group=="later","high","low")]
v <- old("amounts_library")[target=="Zhao" & age=="adult" & zone=="center"]
# Keep the 87u weighted-sum and inverse t allowance of 2e-10
# absolute plus 1e-11 relative. Verify signs and the LP independently.
compare_tables("97c16_values",l,v[,names(l),with=FALSE],c("sample","group"),
      "log2_cpm",atol=2e-10,rtol=1e-11)
e <- old("amounts")[target=="Zhao" & age=="adult" & zone=="center",
      .(mark,group=ifelse(group=="high","later","earlier"),delta,lo,hi)]
r <- old("context")[target=="Zhao" & model=="all_measured" & age=="adult" & zone=="center",
      .(mark,group="observed",delta,lo,hi)]
compare_tables("97c16_effects",s[,!"n"],rbind(e,r),c("mark","group"),
     c("delta","lo","hi"),atol=2e-10,rtol=1e-11,thresholds=list(delta=0,lo=0,hi=0))
key <- old("history_libraries")[target=="Zhao" & model=="all_measured" & age=="adult" & subset=="original"]
compare_tables("97c16_bounds",u[,!"shortfall"],key[genotype=="ctrl",.(sample,lower=lo_bound,upper=hi_bound)],
      "sample",c("lower","upper"),atol=2e-10,rtol=1e-11)
compare_tables("97c16_observed",a[mark=="ac",.(sample,observed)],key[,.(sample,observed)],
      "sample","observed",atol=2e-10,rtol=1e-11)
lp <- old("history_check_lp")[target=="Zhao" & model=="all_measured" & age=="adult" & subset=="original"]
compare_tables("97c16_lp",u[,!"shortfall"],lp[,.(sample,lower=lp_low,upper=lp_high)],
      "sample",c("lower","upper"),atol=2e-6)
stopifnot(all(u$shortfall>0))
p <- "dampening_changes.tsv"
rows <- list(
 claim("A6","later ub","+0.34",s[group=="later" & mark=="ub",delta],2,p),
 claim("A6","earlier ub","+0.36",s[group=="earlier" & mark=="ub",delta],2,p),
 claim("A6","later ac","−0.25",s[group=="later" & mark=="ac",delta],2,p),
 claim("A6","earlier ac","−0.53",s[group=="earlier" & mark=="ac",delta],2,p),
 claim("A6","minimum mutant ratio","0.372",a[mark=="ac" & genotype=="mut",min(observed)],3,"dampening_libraries.tsv"),
 claim("A6","maximum control upper bound","0.260",max(u$upper),3,"dampening_bounds.tsv"),
 claim("A6","Frank age reversal","one age reversal",as.integer(all(f$observed_reversal & f$predicted_reversal)),
       -1,"dampening_frank.tsv","contrasts","Fitted on the same ages.",target=1))
save_checks("97c16",do.call(rbind,rows))

