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
out <- "29_joint/tables"
target <- new("changed_classification.tsv")
stopifnot(nrow(target)==2L,all(target$landmark=="ub_2815"),!any(target$joint_changed))
profiles <- new("threshold_estimates.tsv")
stopifnot(!any(profiles$direction),!any(profiles$interval),all(profiles[scope=="holdout",change]==0))
print(profiles[,.(n_changed=sum(change!=0),largest=max(abs(change))),by=scope])
compare_tables("29j06_chromosomes",new("event_chromosomes.tsv"),old("event_chromosomes.tsv"),
          c("scope","chrom"))
# Exact numerators and denominators, n chromosomes and sample
# multiplicities. The bounded-to-unbounded risk ratio transform can
# amplify the final digit. Require 1e-12 relative in finite ratios.
x <- new("event_rates.tsv")
y <- old("event_rates.tsv")
measures <- c("case_rate","other_rate","diff","diff_lo","diff_hi","rr","rr_lo","rr_hi","fraction_events_captured")
compare_tables("29j06_rates",x,y,c("subset","endpoint"),measures,atol=3e-14,rtol=1e-12,
         thresholds=list(diff=0,diff_lo=0,diff_hi=0,rr=1,rr_lo=1,rr_hi=1))
a <- new("acquired_peaks.tsv")
b <- old("acquired_peaks.tsv")
fields <- c("e_me3_d","me3_d","ub_d","ac_d","atac_d","ring_d","k36me2_d","k36me3_d","sum_d","hmc_d")
source("shared/measurements.R")
b[,(fields):=lapply(.SD,float32),.SDcols=fields]
compare_tables("29j06_peaks",a,b,"landmark",c("ref_ctrl","ref_mut","rna_cov_change","pc_d"),atol=2e-14)
for (file in c("P12_assignments","K36_assignments")) {
  name <- paste0(file,".tsv")
  compare_tables(paste0("29j07_",file),new(name),old(name),"id")
}
# Fixed assignment labels and all effective counts are exact. Allow
# 2e-10 absolute on double OLS residual sums across thousands of sites.
name <- "assignment_checks.tsv.gz"
keys <- c("mode","set","early","k36")
numeric <- c("relative_new_contrast","cross_contrast","GT1_contrast","me3_d",
              "me3_d_contrast","adjusted","adjusted_contrast")
compare_tables("29j07_assignments",new(name),old(name),keys,numeric,atol=2e-10)
name <- "assignment_summary.tsv"
compare_tables("29j07_summary",new(name),old(name),c("mode","set","vary","metric"),
          c("observed","min_alt","max_alt","p50_alt"),atol=2e-10)
name <- "adult_label_checks.tsv"
x <- new(name)
compare_tables("29j07_adult",x,old(name),setdiff(names(x),"estimate"),"estimate",atol=2e-9,thresholds=list(estimate=0))
