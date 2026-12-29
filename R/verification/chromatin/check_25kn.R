# Rscript verification/chromatin/check_25kn.R
# Exact displayed values at each original significant/fixed precision.
# The null and pooled tables used round(3) on array values. Preserve
# that operation including round-to-even at displayed midpoint ties.
source("verification/chromatin/compare_printed.R")
root <- "../reviews/opus_audit"
d <- file.path(root,"code_delegates_2/results")
v <- file.path(root,"code_delegates_2/verify/results")
p <- file.path(root,"ring1b_propagation/results")
q <- file.path(root,"ring1b_propagation/verify/results")
f <- file.path(root,"fix_rerun/results")
base <- "25_assays/tables"
read <- function(name,sub="ring") fread(file.path(base,sub,paste0(name,".tsv")),na.strings=c("NA",""))
reference <- function(dir,name) fread(file.path(dir,paste0(name,".tsv")),na.strings=c("NA",""))
me3 <- read("me3_active_pairings","reassignment")
compare_printed("25k_me3",me3[,!c("direct")],reference(d,"me3_active_pairings"),c("pairing","ctrl","mut"),"%.4f")
m <- read("me3_summary","reassignment")[,.(pairing=pairs,effects,n_positive,mean)]
compare_printed("25k_me3_summary",m,reference(v,"v5_me3_active_pairings"),"pairing","%.4f","mean")
for (name in c("pairing_sensitivity","pairing_sensitivity_summary")) {
  x <- read(name,"reassignment")[cohort=="all",!c("cohort")]
  detailed <- name=="pairing_sensitivity"
  columns <- if(detailed)c("adj_mean","raw_mean") else c("original_adj","original_raw","adj_min","adj_max")
  compare_printed(paste0("25k_",name),x,reference(d,name),c("assay","quantity",if(detailed)"pairing"),
                  if(detailed)"%.5g" else "%.4g",columns)
}
compare_printed("25k_null",read("null_pairs","reassignment"),reference(d,"null_pairs"),
                c("assay","date","kind","A","B"),"%.4f")
round_even <- function(x) round(x*1000)/1000
for (name in c("null_pairs_abs_summary","ring1b_pooled_controls")) {
  x <- if(name=="null_pairs_abs_summary") read(name,"reassignment") else read("mean_of_effects")
  keys <- if(name=="null_pairs_abs_summary") c("assay","kind") else "A"
  vars <- setdiff(names(x),keys)
  x[,(vars):=lapply(.SD,round_even),.SDcols=vars]
  compare_tables(paste0("25l_",name),x,reference(d,name),keys)
}
compare_printed("25l_enrichment",read("ring1b_raw_enrichment"),reference(d,"ring1b_raw_enrichment"),
                c("sample","date"),"%.4f")
compare_printed("25l_legacy_labels",read("historical_deletion_split"),reference(d,"ring1b_by_deletion"),
                "pair","%.4f")
compare_printed("25l_control_mean",read("pooled_mean_shares"),reference(v,"v2_ring1b_pooled"),
                c("library","reference"),"%.4f")
compare_printed("25l_pair",read("ring1b_by_pair")[version=="reported",!c("version")],
                reference(v,"v6_ring1b_by_pair"),c("pair","date"),"%.4f")
old <- reference(v,"v6_ring1b_260810_only")
setnames(old,1L,"cohort")
compare_printed("25l_sets",read("ring1b_sets")[version=="reported",!c("version")],old,"cohort","%.4f")
x <- read("labelled_pairs")[release=="reported",!c("release")]
compare_printed("25m_labels",x,reference(p,"opus_pair_contrasts"),c("A","B","unit"),"%.4f")
old <- reference(p,"opus_pair_summary")
setnames(old,1L,"quantity")
compare_printed("25m_labels_summary",read("pair_summary")[release=="reported",!c("release","primary")],
                old,"quantity","%.4f")
x <- read("cross_pairs")[release=="reported"]
old <- reference(q,"opus_cross_pairs")
compare_printed("25m_all_pairs",x[,names(old),with=FALSE],old,c("A","B"),"%.4f")
est <- read("quiet_correlations")[release=="reported",!c("release")]
stopifnot(all(round(as.numeric(est),3)==c(.858,.334,.943,-.066,.563)))
for (name in c("compartment_by_pair","compartment_means")) {
  y <- reference(p,if(name=="compartment_by_pair")"compartment_matched_by_pair" else "compartment_matched_by_pair_wide")
  x <- read(name)[version=="halfpair" & focal %in% c("active","me3_only") & pc!="mid(q2)"]
  compare_printed(paste0("25n_",name),x[,names(y),with=FALSE],y,
                  c("focal","pc",if("pair" %in% names(y))"pair"),"%.4f")
}
compare_printed("25n_matched",read("matched_cohorts"),reference(f,"ring1b_matched_all4_vs_260810"),
                c("version","pairs","focal","pc"),"%.6f",c("mean","min","max"))
compare_printed("25n_unmatched",read("unmatched_cohorts"),reference(f,"ring1b_summary_all4_vs_260810"),
                c("version","pairs","table","pcq","cls","dist"),"%.6f",c("mean","min","max"))
compare_printed("25n_assays",read("assay_cohorts"),reference(f,"ring1b_other_assays_all4_vs_260810"),
                c("source","quantity","pairs"),"%.6f",c("mean","min","max"))
