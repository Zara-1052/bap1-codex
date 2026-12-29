# 24_normalization/section_24nx_consequences.R
# Which estimates and direction calls change after correction?
# Units are a fitted class, a date-specific estimate and a fixed peak.
# Inputs are the original 24nk/l results and the revised 24nr/v/w results.
# Outputs are tables/exact/class_changes.tsv.gz, sign_tallies.tsv,
# calls_by_mark.tsv and resolution_changes.tsv.
# Working directory is research/R
# Rscript 24_normalization/section_24nx_consequences.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/bin_matrices.R")
root <- peak_result_dir("24_normalization","tables")
out <- file.path(root,"exact")
classes <- c("active","ov_up","ub_other","flank","quiet_inter","quiet_genic","me3_only","ov_down","hox")
keys <- c("system","mark","method","unit","cls")

# 24nx.1  Preserve sign changes and the underlying effect in each date ----
changes <- list()
for (release in names(suffixes)) {
  first <- fread(table_file(root,"class_effects_by_unit",release),colClasses=list(character="unit"))
  last <- fread(table_file(out,"class_effects_by_unit",release),colClasses=list(character="unit"))
  stopifnot(!anyDuplicated(first,by=keys),!anyDuplicated(last,by=keys))
  m <- merge(first,last,by=keys,suffixes=c("_before","_after"),all=TRUE)
  stopifnot(all(m$share_effect_before==m$share_effect_after))
  m[,shift:=effect_after-effect_before]
  m[,changed_sign:=sign(effect_before)!=sign(effect_after)]
  changes[[release]] <- m
}
table <- rbindlist(changes,idcol="release")
write_precise(table,file.path(out,"class_changes.tsv.gz"))
print(table[release=="main" & changed_sign==TRUE,.(mark,unit,method,cls,effect_before,effect_after)])

# 24nx.2  Check the full range of methods, with and without the background family ----
# This range is descriptive. It cannot be treated as a confidence interval.
signs <- list()
for (folder in c(root,out)) {
  version <- if (folder==root) "historical" else "exact"
  d <- fread(table_file(folder,"class_effects_summary","main"),na.strings="NA")[
                     system=="adult" & mark=="H2AK119ub"]
  for (k in classes) {
    for (include in c(TRUE,FALSE)) {
      rows <- if (include) seq_len(nrow(d)) else which(!startsWith(d$method,"M8"))
      x <- d[[k]][rows]
      signs[[paste(version,k,include)]] <- data.table(version=version,class=k,background=include,
          methods=length(x),lowest=min(x),highest=max(x),n_negative=sum(x<0),
          n_positive=sum(x>0),reversal_offset=-d[[k]][d$method=="M1_depth"])
    }
  }
}
tally <- rbindlist(signs)
print(tally[background==TRUE & class %in% c("active","ov_down","hox")])
write_precise(tally,file.path(out,"sign_tallies.tsv"))

# 24nx.3  Report every affected peak family without conflating repeated observations ----
# One peak can change in several fits. The numbers here are changes per
# model. Each file in the model column points to the actual QL result.
tests <- rbindlist(lapply(marks,function(assay) {
  changes <- fread(file.path(out,paste0(assay,"_model_changes.tsv")))
  old <- fread(file.path(root,paste0("peak_calls_",assay,".tsv")))
  new <- fread(file.path(out,paste0("peak_calls_",assay,".tsv")))
  key <- c("mark","method","design")
  both <- merge(old,new,by=key,suffixes=c("_before","_after"))
  merge(changes,both,by=key)
}))
stopifnot(all(tests$n_tested_before==tests$n_tested_after))
write_precise(tests,file.path(out,"calls_by_mark.tsv"))
print(tests[calls>0,.(mark,method,design,n_tested_before,calls,signs,up_before,up_after,down_before,down_after)])

# 24nx.4  Check the scale at each distribution-estimator resolution ----
# In ESC the original decimal rule already included all six exactly
# half-readable 10 kb blocks. The independent verifier did not.
keys <- c("system","mark","suffix","bin","unit")
earlier <- fread(file.path(root,"csif_binsize_offsets.tsv"),na.strings=c("","NA"),colClasses=list(character="unit"))
revised <- fread(file.path(root,"corrected/csif_binsize_offsets.tsv"),na.strings=c("","NA"),colClasses=list(character="unit"))
resolution <- merge(earlier,revised,by=keys,suffixes=c("_before","_exact"),all=TRUE)
resolution[,difference:=S_exact-S_before]
resolution[,changed_sign:=sign(S_exact)!=sign(S_before)]
print(resolution[order(-abs(difference))][1:6])
write_precise(resolution,file.path(out,"resolution_changes.tsv"))
cat("Saved side-by-side effects and direction changes in",out,"\n")

