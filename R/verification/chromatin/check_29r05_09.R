source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("shared/measurements.R")
out <- "29_raw/tables"
# Use the 29j rates precision for empirical limits and require
# unchanged intervals relative to zero and one. Use 2e-13 relative
# and absolute for direct signal summaries and 2e-8 + 2e-10 relative
# for logistic fit results as in 29e. Compare weights to 1e-10.
rates <- c("case_rate","other_rate","diff","diff_lo","diff_hi","rr","rr_lo","rr_hi","fraction_events_captured")
compare_rates <- function(tag,name,archive,keys=c("subset","endpoint")) {
  compare_tables(paste0("29",tag),new(name),archive,keys,rates,atol=1e-12,rtol=1e-13,
     thresholds=list(diff=0,diff_lo=0,diff_hi=0,rr=1,rr_lo=1,rr_hi=1))
}
first <- "ring_rates_pre_zero_fix.tsv"
compare_rates("r05_initial",first,record("../investigations/polycomb/earlier",first))
compare_rates("r05_rates","ring_rates.tsv",old("ring_rates.tsv"))
x <- new(first)
y <- new("ring_rates.tsv")
stopifnot(identical(x[,!c("rr_lo","rr_hi")],y[,!c("rr_lo","rr_hi")]),
          sum(is.na(y$rr_lo) & !is.na(x$rr_lo))==3L,sum(is.na(y$rr_hi) & !is.na(x$rr_hi))==3L)
print(new("ring_zero_events.tsv"))
name <- "ring_distribution.tsv"
compare_tables("29r05_distribution",new(name),old(name),c("measure","group"),
       c("mean","q10","q25","median","q75","q90"),atol=2e-13,rtol=2e-13)
name <- "ring_influence.tsv"
x <- new(name)
y <- old(name)
stopifnot(identical(x$landmark,y$landmark))
compare_tables("29r05_influence",x,y,"landmark",
       c("map30_LFC","ctrl_frac","mut_frac","weighted_signal","drop_effect","influence"),
       atol=2e-13,rtol=2e-13,thresholds=list(influence=0))
name <- "ring_match_support.tsv"
x <- new(name)
compare_tables("29r06_support",x,old(name),"model",setdiff(names(x),c("model","k")),
               atol=2e-8,rtol=2e-10,thresholds=list(max_abs_smd=1e-5))
name <- "ring_weights.tsv.gz"
compare_tables("29r06_weights",new(name),old(name),c("model","landmark"),c("w_new","w_rest"),
               atol=1e-10,thresholds=list(w_new=0,w_rest=0))
keys <- c("mode","adjustment","scope","measure")
name <- "ring_robustness.tsv.gz"
fields <- c("estimate","low","high","welch_low","welch_high","cross_min","earlier")
compare_tables("29r07_robust",new(name),old(name),keys,c("ess_new","ess_rest",fields),
               atol=2e-8,rtol=2e-10,thresholds=setNames(rep(list(0),length(fields)),fields))
name <- "ring_effect_libraries.tsv.gz"
compare_tables("29r07_libraries",new(name),old(name),c(keys,"condition","rep"),
       c("ess_new","ess_rest","log2_ratio"),atol=2e-8,rtol=2e-10,thresholds=list(log2_ratio=0))
name <- "ring_overlap_sensitivity.tsv"
compare_rates("r08_rates",name,old(name),c("subset","endpoint","exposure"))
name <- "ring_gradient.tsv"
x <- new(name)
y <- old(name)
for (field in c("median_plot","med_me3","med_ac")) y[,(field):=float32(y[[field]])]
compare_tables("29r08_gradient",x,y,c("group","low","high"),"median_d",atol=2e-13,rtol=2e-13)
print(new("ring_gradient_bins.tsv.gz")[,.(n=.N,rounded_label_changes=sum(bin!=display_bin))])
name <- "ring_events.tsv"
x <- new(name)
y <- old(name)
single <- c("ub_d","ac_d","atac_d","e_me3_d","me3_d","k36me2_d","k36me3_d","mc_d","hmc_d","sum_d",
            "ring_c","ring_m","ring_d")
y[,(single):=lapply(.SD,float32),.SDcols=single]
compare_tables("29r08_events",x,y,"landmark",c("ref_ctrl","ref_mut","pc_d"),atol=2e-13,rtol=2e-13)
name <- "ring_matched.tsv"
x <- new(name)
fields <- setdiff(names(x),c("model","feature","n_new","n_rest","n_positive_new","n_positive_rest"))
compare_tables("29r09_risks",x,old(name),c("model","feature"),fields,atol=2e-8,rtol=2e-10,
            thresholds=list(relative=1,relative_low=1,relative_high=1,effect_low=0,effect_high=0))
print(x[feature=="reproducible",.(model,relative,relative_low,relative_high)])
