# Rscript verification/chromatin/check_24k.R
# Require exact membership counts. Allow 5e-12 for logs and the QR vs
# SVD projection in the out-of-sample regression, no sign crossings.
source("verification/chromatin/compare_tables.R")
out <- "24_scale/tables/selection"
audit <- "../reviews/opus_audit/code_delegates_1"
target <- file.path(audit,"results")
for (item in c("quiet_selection_bias","quiet_selection_bias_summary","selection_interaction")) {
  current <- fread(file.path(out,paste0(item,".tsv")))
  original <- if (item=="selection_interaction") "c16_f7_interaction" else paste0("c5_",item)
  key <- if (endsWith(item,"summary")) c("outcome_date","relation") else c("outcome_date","peak_source")
  compare_tables(paste0("24k_",item),current,file.path(target,paste0(original,".tsv")),key,
    intersect(names(current),c("quiet_mb","quiet_shift","me3_shift","orig_label_quiet_shift",
                               "me3_minus_quiet","pred","resid")),atol=5e-12,thresholds=list(resid=0))
}
# Parse the two printed provenance runs separately. The missing-July
# version gave no "neither" for DiffBind and no result for K119ub_ctrl.
lines <- readLines(file.path(audit,"verify/logs/v0_mut_peak_provenance.log"))
data <- lines[grepl(" hit_by_mut6=",lines)]
field <- function(name) {
  match <- grepl(paste0(" ",name,"="),data)
  value <- rep(NA_integer_,length(data))
  value[match] <- as.integer(sub(paste0(".* ",name,"=([0-9]+).*"),"\\1",data[match]))
  value
}
log <- data.table(set=sub(" n=.*","",data),n=field("n"),control=field("hit_by_ctrl6"),
                  mutant=field("hit_by_mut6"),neither=field("hit_by_neither"))
peaks <- fread(file.path(out,"peak_provenance.tsv"))
compare_tables("24k_peak_hits",peaks[,.(set,n,control,mutant,neither)],tail(log,8),"set")
earlier <- peaks[set!="K119ub_ctrl",.(set,n,control,mutant=previous_mutant,
                    neither=ifelse(grepl("DiffBind",set),NA_integer_,previous_neither))]
compare_tables("24k_earlier_hits",earlier,head(log,7),"set")
lab <- readLines(file.path(audit,"logs/c13_ctrl_peak_provenance.log"))
sources <- lab[grepl(" peaks=",lab)]
reported <- data.table(peak_source=sub(" peaks=.*","",sources),
                       n_peaks=as.integer(sub(".*peaks=([0-9]+).*","\\1",sources)),
                       hits=as.integer(sub(".*hit=","",sources)))
compare_tables("24k_controls",file.path(out,"control_sources.tsv"),reported,"peak_source")
compare_tables("24k_consensus_bp",file.path(out,"control_bp.tsv"),
               data.table(consensus=101424863,union=139328486,two_or_more=95277535),"consensus")
