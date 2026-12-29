# 24_normalization/section_24np_benchmark.R
# Can a retrospective normalization recover a fly-calibrated ESC change?
# Unit is an ESC submission pair or one adult cerebellar collection date.
# Inputs are 27i ChIP-Rx, 28 expansion carry-over and 24nj/k scale estimates.
# Outputs include tables/esc_benchmark*, adult_offsets*, cross_mark_shared_dates,
# ecoli_vs_methods and separate corrected date comparisons.
# Working directory is research/R
# Rscript 24_normalization/section_24np_benchmark.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/independent_scales.R")
root <- peak_result_dir("24_normalization","tables")
# After 24nv, BAP1_NORM_EXACT=yes reads the exact-slot branch and
# writes its separate benchmark and adult summaries.
exact <- Sys.getenv("BAP1_NORM_EXACT")=="yes"
if (exact) root <- file.path(root,"exact")
reference <- fread("27_esc/tables/calibration/conway_ev_scales.tsv")
carry <- fread("28_spike/tables/expansion/per_library_log2.tsv",colClasses=list(character="collection_date"))
main <- fread(file.path(root,"library_scales.tsv"),na.strings="NA")
null <- fread(file.path(root,"library_scales_k36.tsv"),na.strings="NA")
shared_dates <- c("2024-01-03","2024-07-25","2025-04-01")

# 24np.1  Keep the two calibrated comparisons separate ----
# An input-corrected multiplier from 27i and the number of readable
# midpoints determine the scale against which every estimator is scored.
score_pairs <- function(lib,keep_empty=FALSE) {
  control <- reference[match(lib$name,title)]
  stopifnot(identical(lib$name,control$title))
  lib[,a_true:=log2(N*control$rx_factor)]
  statistics <- c("a_true",grep("^M",names(lib),value=TRUE))
  rows <- rbindlist(lapply(statistics,function(k) {
    if (!keep_empty && all(is.na(lib[[k]]))) return(NULL)
    delta <- by_unit(lib,lib[[k]])
    data.table(mark=lib$mark[1L],method=k,unit=names(delta),S=unname(delta))
  }))
  true <- rows[method=="a_true",.(unit,S_true=S)]
  true[rows,on="unit"]
}
results <- rbindlist(lapply(c("H2AK119ub","H3K27me3"),function(assay) {
  score_pairs(main[system=="esc" & mark==assay])
}))
results[,fraction_recovered:=S/S_true]
setcolorder(results,c("mark","method","unit","S","S_true","fraction_recovered"))
benchmark <- dcast(results,method~mark+unit,value.var="S",sep="__")
print(benchmark[method %in% c("a_true","M7_csif","M6a_unmarked_far100","M3_tmm_peaks")])
write_precise(results,file.path(root,"esc_benchmark.tsv"))
write_precise(benchmark,file.path(root,"esc_benchmark_wide.tsv"))
# In a near-null comparison division by the benchmark is unstable.
# Report a difference in log2 units for the H3K36me2 negative control.
negative <- score_pairs(null[mark=="H3K36me2"],keep_empty=TRUE)
negative[,error:=S-S_true]
setcolorder(negative,c("mark","method","unit","S","S_true","error"))
print(negative[method %in% c("a_true","M7_csif","M6a_unmarked_far100")])
write_precise(negative,file.path(root,"esc_null_control_k36.tsv"))

# 24np.2  Separate a reproducible reference from a calibrated reference ----
# Carry-over in the cerebellar samples is a diagnostic and is not the
# deliberately added fly reference used in the ESC comparison.
ec <- carry[mark=="H2AK119ub",.(unit=collection_date,genotype,log2_mouse_over_ecoli)]
change <- by_unit(ec,ec$log2_mouse_over_ecoli)
external <- data.table(system="adult",mark="H2AK119ub",method="M0_ecoli_carryover",
                       unit=names(change),S=unname(change))
for (version in if (exact) "historical" else c("historical","combined")) {
  suffix <- if (version=="historical") "" else "_combined"
  folder <- if (version=="historical") root else file.path(root,"corrected")
  dir.create(folder,showWarnings=FALSE)
  offsets <- fread(file.path(root,paste0("genotype_offsets_by_unit",suffix,".tsv")),
                   colClasses=list(character="unit"))
  adult <- rbind(offsets[system=="adult"],external)
  stopifnot(!anyDuplicated(adult,by=c("mark","method","unit")))
  wide <- dcast(adult,method~mark+unit,value.var="S",sep="__")
  statistics <- adult[,.(mean=mean(S),sd=sd(S),min=min(S),max=max(S),n=.N,n_pos=sum(S>0)),by=.(mark,method)]
  print(statistics[method %in% c("M2a_lab_tracks","M0_ecoli_carryover")])
  write_precise(adult,file.path(folder,"adult_offsets_by_date.tsv"))
  write_precise(wide,file.path(folder,"adult_offsets_wide.tsv"))
  write_precise(statistics,file.path(folder,"adult_offset_consistency.tsv"))

  # 24np.3  Restrict cross-mark comparisons to the three shared dates ----
  # Keep empty method-by-date cells visible for methods that were not
  # estimable or did not apply to a particular assay.
  shared <- CJ(unit=shared_dates,method=unique(adult$method))
  for (assay in marks) {
    x <- adult[mark==assay]
    shared[x,on=.(unit,method),(assay):=i.S]
  }
  setnames(shared,"unit","date")
  write_precise(shared,file.path(folder,"cross_mark_shared_dates.tsv"))
  compare <- dcast(adult[mark=="H2AK119ub"],unit~method,value.var="S")
  differences <- rbindlist(lapply(setdiff(names(compare),"unit"),function(k) {
    a <- compare[[k]]
    b <- compare$M0_ecoli_carryover
    data.table(method=k,pearson_r_with_ecoli_across_4_dates=if(sd(a)>0) cor(a,b) else NA_real_,
               mean_S_minus_ecoli=mean(a-b))
  }))
  write_precise(differences,file.path(folder,"ecoli_vs_methods.tsv"))
}
cat("Saved calibrated and date-matched comparisons in",root,"\n")

