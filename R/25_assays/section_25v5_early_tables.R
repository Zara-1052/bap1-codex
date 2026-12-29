# 25_assays/section_25v5_early_tables.R
# Which measurements were absent from the early pair tables, and what
# changed when the enrichment warnings became actual exclusions?
# Historical tables. Use 25h for the reported and revised comparisons.
# Unit: an assay, mapping route and numbered control–mutant pair.
# Inputs: 25f–h and 25v4. Outputs: tables/revisions/first_reports/
# with unmasked pair tables, missing diagnoses and revisions to means.
# Working directory: research/R
# Rscript 25_assays/section_25v5_early_tables.R

library(data.table)
setDTthreads(1L)
source("25_assays/excess_share.R")
source("shared/precision.R")
root <- "25_assays/tables"
out <- file.path(root,"revisions/first_reports")
raw <- fread(file.path(root,"share/unit_effects.tsv"))
coverage <- fread(file.path(out,"pair_coverage.tsv"))
initial <- fread(file.path(out,"first_diagnostic.tsv"))
complete <- fread(file.path(root,"excess/snr_diagnostic.tsv"))[release=="reported"]
hox <- fread(file.path(root,"excess/hox_pair_effects.tsv"))
published <- fread(file.path(root,"pairs/pair_table.tsv"))[release=="reported"]
published_summary <- fread(file.path(root,"pairs/key_numbers.tsv"))[release=="reported" & cohort=="all"]
reference <- "H2AK119ub_adult_reference"
ids <- c("assay","route","unit")
regions <- c("quiet_inter","quiet_genic","quiet","flank","ub_other","active",
             "bivalent","me3_only","ov_up","ov_down")
adjusted <- paste0("adj_",c("me3_only","active","bivalent","ub_other","ov_up","ov_down"))

# 25v5.1  Recreate the shared, unadjusted estimates for each numbered pair ----
# The first reports read six significant digits of each unit estimate,
# except for the independent adult reference calculation. The Hox and
# background tables were written to five significant digits.
pairs <- raw[definition=="historical" & unit_type=="pair" & dedup=="unique",
             c(ids,regions),with=FALSE]
pairs[assay!=reference,(regions):=lapply(.SD,reported,6L),.SDcols=regions]
pairs[,me3_only_minus_quiet:=me3_only-quiet]
pairs[,me3_only_minus_quiet_inter:=me3_only-quiet_inter]
pairs[,me3_only_minus_quiet_genic:=me3_only-quiet_genic]
pairs[,quiet_genic_minus_quiet_inter:=quiet_genic-quiet_inter]
pairs[,me3_only_minus_active:=me3_only-active]
pairs[,ov_down_minus_quiet:=ov_down-quiet]
cluster <- hox[,.(assay,route="pairs",unit=pair,hox=reported(log2_share_ratio,5L),
                  R_hox=reported(R_hox,5L))]
stopifnot(!anyDuplicated(pairs,by=ids),!anyDuplicated(cluster,by=ids))
together <- merge(pairs,cluster,by=ids,all.x=TRUE)
together[,hox_minus_quiet:=hox-quiet]
stopifnot(all(is.na(together$hox)==(together$route!="pairs")))
print(together[assay=="H2AK119ub_P12" & route=="pairs",.(unit,quiet,me3_only,hox)])

# 25v5.2  Leave unavailable diagnostics missing rather than dropping pairs ----
# This version of the table includes every defined excess ratio. At
# this point the warnings still had no effect on the manuscript table.
join_ratios <- function(data,diagnostic) {
  d <- diagnostic[unit_type=="pair"]
  d[,c("assay","route"):=tstrsplit(assay,"|",fixed=TRUE)]
  columns <- c("R_quiet",adjusted)
  d <- displayed(d[,c(ids,columns),with=FALSE],columns,5L)
  stopifnot(!anyDuplicated(d,by=ids),!anyDuplicated(data,by=ids))
  result <- merge(data,d,by=ids,all.x=TRUE)
  result[,adj_hox:=positive_log_ratio(R_hox,R_quiet)]
  stopifnot(nrow(result)==nrow(data))
  result
}
in_first <- coverage[early_pairs==TRUE,..ids]
available <- merge(together,in_first,by=ids)
early <- join_ratios(available,initial)
missing <- early[is.na(R_quiet),..ids]
print(missing)
late <- copy(together)
for (region in c("ub_other","ov_up","bivalent","ov_down","hox"))
  late[,(paste0(region,"_minus_active")):=get(region)-active]
all_pairs <- join_ratios(late,complete)
write_precise(early,file.path(out,"early_pairs.tsv"))
write_precise(all_pairs,file.path(out,"all_pairs.tsv"))

# 25v5.3  Isolate what completing the missing assay would change ----
# Use the same 18 units and fields. Four P12 H2AK119ub pairs later
# acquired a quiet-based reference. Their raw ratios were already known.
completed <- join_ratios(available,complete)
to_long <- function(d) {
  quantities <- setdiff(names(d),c(ids,"R_hox","R_quiet"))
  melt(d,id.vars=ids,measure.vars=quantities,variable.name="quantity",
       variable.factor=FALSE,value.name="effect")
}
pair_changes <- function(a,b) {
  id <- c(ids,"quantity")
  d <- merge(to_long(a),to_long(b),by=id,suffixes=c("_first","_later"))
  d[,status:=fcase(is.na(effect_first)&is.finite(effect_later),"added",
                   is.finite(effect_first)&is.na(effect_later),"omitted",
                   is.na(effect_first)&is.na(effect_later),"missing in both",
                   effect_first==effect_later,"unchanged",default="changed")]
  d[,difference:=effect_later-effect_first]
  d
}
completion <- pair_changes(early,completed)
write_precise(completed,file.path(out,"early_completed.tsv"))
write_precise(completion,file.path(out,"completion_changes.tsv"))
print(completion[status=="added",.N,by=quantity])

# 25v5.4  Which finite ratios were withheld after the rule changed? ----
# Compare the same units before and after the enrichment gate. The
# later table added two closure quantities. Restrict the comparison to
# common columns so they do not count as changes in existing estimates.
common <- published[,names(all_pairs),with=FALSE]
gate <- pair_changes(all_pairs,common)
print(gate[status=="omitted",.N,by=.(assay,route,quantity)])
write_precise(gate,file.path(out,"threshold_changes.tsv"))

# Group finite contrasts after the rounded file inputs but before the
# five-digit export of the paired table. All four RING1B pairs were in
# these intermediate versions. See 25h for the three-pair restriction.
summarize_pairs <- function(x) {
  values <- to_long(x)
  values[is.finite(effect),.(mean=mean(effect),min=min(effect),max=max(effect),
      n_negative=sum(effect<0),n_units=.N),by=.(assay,route,quantity)]
}
early_stats <- summarize_pairs(early)
updated_stats <- summarize_pairs(completed)
all_stats <- summarize_pairs(all_pairs)
summary_keys <- c("assay","route","quantity")
before_after <- merge(all_stats,published_summary[,names(all_stats),with=FALSE],
                      by=summary_keys,all.x=TRUE,suffixes=c("_before","_after"))
before_after[,change:=mean_after-mean_before]
before_after[,sign_changed:=sign(mean_after)!=sign(mean_before)]
before_after[,removed:=n_units_before-fifelse(is.na(n_units_after),0L,n_units_after)]
print(before_after[removed>0L,.(assay,route,quantity,n_units_before,n_units_after,mean_before,mean_after)])
write_precise(early_stats,file.path(out,"early_key_numbers.tsv"))
write_precise(updated_stats,file.path(out,"completed_key_numbers.tsv"))
write_precise(all_stats,file.path(out,"all_key_numbers.tsv"))
write_precise(before_after,file.path(out,"threshold_means.tsv"))
cat(nrow(early_stats),"early,",nrow(updated_stats),"after completing P12, and",nrow(all_stats),
    "all-route statistics saved in",out,"\n")
