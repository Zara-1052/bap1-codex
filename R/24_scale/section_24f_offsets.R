# 24_scale/section_24f_offsets.R
# Does equalizing the high percentile predict the loss of total signal?
# Unit: a within-date contrast of mean log2 signal over adult libraries.
# Inputs: 24c2 depth reconciliation and 24e measured factors and totals.
# Outputs: tables/trace/factors.tsv, date_effects.tsv, offset_summary.tsv,
# predictions.tsv, RMS discrepancies and December-version sensitivity.
# Working directory: research/R
# Rscript 24_scale/section_24f_offsets.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
out <- file.path(peak_result_dir("24_scale","tables"),"trace")
catalog <- fread("24_scale/tables/trace/version_hashes.tsv",colClasses=list(character="date"))
libs <- catalog$lib
input <- fread(file.path(out,"quantiles.tsv"))
observed <- fread("24_scale/tables/trace/chr19_ratios.tsv")
class_sums <- fread(file.path(out,"class_sums.tsv"))
class_sums[,quiet:=quiet_inter+quiet_genic]
class_sums[,outside_peaks:=quiet+flank]
class_sums[,readable_total:=rowSums(.SD),.SDcols=class_names[1:7]]
class_sums[,c("date","genotype"):=list(catalog$date[match(sub("_dec","",lib),libs)],
                                        catalog$genotype[match(sub("_dec","",lib),libs)])]
stopifnot(!anyNA(class_sums$date),!anyDuplicated(class_sums,by=c("lib","type")))

# 24f.1  Separate the final factor from the cumulative plotting scale ----
# Earlier normalization passes are already in some inputs. The apparent
# reciprocal factor on chromosome 19 is measured at signal >3 and rounded
# to four decimals only for the historical display.
take <- function(x,k) x[type==k][match(libs,lib)]
plotted <- take(class_sums,"rnorm")
all_frag <- take(class_sums,"frag_all")
q30 <- take(class_sums,"frag_q30u")
factors <- catalog[,.(lib,date,genotype)]
factors[,observed_rnorm_over_input:=round(observed$median_gt3[match(lib,observed$lib)],4)]
factors[,lab_rule_nf_on_input_tracks:=take(input,"input")$nf_z99]
factors[,lab_rule_1_over_nf:=1/lab_rule_nf_on_input_tracks]
factors[,z99_rnorm_track:=take(input,"rnorm")$z99]
factors[,z99_frag_all_per_million:=take(input,"frag_all")$z99/(all_frag$n_fragments/1e6)]
factors[,rnorm_total_readable:=plotted$readable_total]
factors[,frag_all_cov_readable:=all_frag$readable_total]
factors[,frag_q30u_cov_readable:=q30$readable_total]
factors[,rnorm_per_frag_all_cov:=rnorm_total_readable/frag_all_cov_readable]
factors[,rnorm_per_frag_q30u_cov:=rnorm_total_readable/frag_q30u_cov_readable]
factors[,rnorm_vs_depth_q30u:=rnorm_total_readable/(frag_q30u_cov_readable/q30$n_fragments)]
factors[,rnorm_vs_depth_all:=rnorm_total_readable/(frag_all_cov_readable/all_frag$n_fragments)]
print(factors[,.(lib,date,observed_rnorm_over_input,lab_rule_1_over_nf,z99_rnorm_track,
                 relative_total=rnorm_total_readable/rnorm_total_readable[lib=="Ctrl1"])])
write_precise(factors,file.path(out,"factors.tsv"))

# 24f.2  Subtract log2 control from log2 mutant within each date ----
# For shares, divide within each library first. A change of scale affects
# both domains and quiet bins by exactly the same amount on this log scale.
groups <- c(class_names[1:7],"quiet","outside_peaks","ub_up","ub_down","ub_invariant")
contrast <- function(x,geno) mean(log2(x[geno=="mut"]))-mean(log2(x[geno=="ctrl"]))
plus_mean <- function(d,label="mean") {
  rbind(d,d[,c(list(date=label),lapply(.SD,mean)),.SDcols=setdiff(names(d),"date")])
}
date_change <- function(d,scale_name,share) {
  x <- copy(d)
  if (share) {
    for (g in groups) x[,(g):=get(g)/readable_total]
  }
  fields <- if (share) groups else c(groups,"readable_total")
  answer <- x[,lapply(.SD,contrast,geno=genotype),by=date,.SDcols=fields][order(date)]
  answer <- plus_mean(answer,"mean_over_dates")
  answer[,scale:=scale_name]
  answer
}
lab_effect <- date_change(plotted,"lab_rnorm",FALSE)
share_effect <- date_change(plotted,"share_rnorm",TRUE)
stopifnot(max(abs(lab_effect$me3_only-share_effect$me3_only-lab_effect$readable_total))<1e-12)
effects <- rbindlist(list(lab_effect,share_effect,
                          date_change(all_frag,"share_frag_all",TRUE),
                          date_change(q30,"share_frag_q30u",TRUE)),use.names=TRUE,fill=TRUE)
print(effects[date=="mean_over_dates",.(scale,quiet,me3_only,active,readable_total)])
write_precise(effects,file.path(out,"date_effects.tsv"))

# Replace four 2025-05-14 records by the earlier December BigWigs.
# All other dates and factor definitions remain unchanged.
alternate <- rbind(plotted[!grepl("[56]$",lib)],class_sums[type=="extra"])
alternate[,lib:=sub("_dec","",lib)]
stopifnot(setequal(alternate$lib,libs))
dec <- rbindlist(list(date_change(alternate,"lab_rnorm_dec250514",FALSE),
                      date_change(alternate,"share_rnorm_dec250514",TRUE)),fill=TRUE)
write_precise(dec,file.path(out,"date_effects_dec_sensitivity.tsv"))

# 24f.3  Compare two predictions for the common offset ----
# On the fragment-count scale a long molecule contributes to many more
# bins than a short molecule. Use total readable BIN COVERAGE for a share.
# The predicted plotting offset is the negative contrast in z99 / depth.
coverage <- class_sums[type %in% c("frag_all","frag_q30u"),
                       .(type,lib,date,readable_cov=readable_total,n_frag=n_fragments,
                         cov_per_fragment=readable_total/n_fragments)]
write_precise(coverage,file.path(out,"coverage_per_fragment.tsv"))
z <- merge(coverage,input[,.(type,lib,z99)],by=c("type","lib"))
z[,genotype:=catalog$genotype[match(lib,libs)]]
prediction <- z[,.(predicted_original_per_fragment= -contrast(z99/n_frag,genotype),
                    predicted_share_scale= -contrast(z99/readable_cov,genotype)),by=.(type,date)]
prediction[,observed_offset:=lab_effect$readable_total[match(date,lab_effect$date)]]
prediction[,resid_original:=observed_offset-predicted_original_per_fragment]
prediction[,resid_share:=observed_offset-predicted_share_scale]
rms <- prediction[,.(observed=mean(observed_offset),fragment=mean(predicted_original_per_fragment),
                     share=mean(predicted_share_scale),rms_fragment=sqrt(mean(resid_original^2)),
                     rms_share=sqrt(mean(resid_share^2))),by=type]
print(rms)
write_precise(prediction,file.path(out,"predictions.tsv"))
write_precise(rms,file.path(out,"prediction_error.tsv"))

# This earlier table reports the positive percentile contrasts before
# their sign is reversed to predict a plotting offset.
offsets <- dcast(prediction,date+observed_offset~type,value.var="predicted_original_per_fragment")
setorder(offsets,date)
offsets[,frag_all:= -frag_all]
offsets[,frag_q30u:= -frag_q30u]
last_pass <- factors[,.(final=contrast(lab_rule_nf_on_input_tracks,genotype)),by=date]
offsets[,final:=last_pass$final[match(date,last_pass$date)]]
offsets <- plus_mean(offsets)
setnames(offsets,c("date","lab_offset_log2_total_rnorm","lab_rule_on_depth_all_log2_z99",
                   "lab_rule_on_depth_q30u_log2_z99","final_run_nf_ratio_log2(inputs 5/6 only RPKM)"))
print(offsets)
write_precise(offsets,file.path(out,"offset_summary.tsv"))
cat("Saved date contrasts and original and corrected predictions in",out,"\n")
