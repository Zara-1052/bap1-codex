# 23_peak_coordinates/section_23co04_scale_overlay.R
# Do the revised peak boundaries change the laboratory H2AK119ub scale or only the labels used to describe it?
# Unit    one tested peak, label count at a threshold, date contrast or selected region
# Inputs  24d–f, 24i–k, 24o and their workbook-coordinate counterparts
# Outputs scale, upper-tail, region selection and overlap changes
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co04_scale_overlay.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "24_scale"
original <- file.path(study,"tables")
revised <- file.path(out,study)

# 23co04.1  Preserve the distinction between BED bases and rounded bins ----
# Adding a base to every tested interval need not affect the 50 bp grid.
# Overlap within a family could also change the union by less than the
# sum of the corrected widths.
read_pair_of_tables <- function(name,keys,fields) {
  a <- fread(file.path(original,"trace",paste0(name,".tsv")))
  b <- fread(file.path(revised,"trace",paste0(name,".tsv")))
  measurement_changes(a,b,keys,fields)
}
widths <- read_pair_of_tables("overlap_totals","set",c("n","bp","union_bp","overlap_earlier"))
print(widths[set=="ub_tests"])
write_precise(widths,file.path(summary_dir,"scale_widths.tsv"))

# 23co04.2  Identify where each percentile was measured ----
# Thresholds depend on the plotted track, common support and manual
# mask. Gained, lost and invariant labels describe the selected bins.
# Include ties as in 24e. A replacement of 'none' by 'up' counts once
# in each class here and leaves the total number selected unchanged.
calls <- c("none","ub_up","ub_down","ub_invariant")
cell <- c("selection","type","lib")
upper <- read_pair_of_tables("threshold_location",cell,c("n_bins",paste0("n_",calls)))
upper_frac <- read_pair_of_tables("threshold_fractions",cell,paste0("f_",calls))
top <- rbind(upper,upper_frac)
print(top[change!=0,.(comparisons=.N,min_shift=min(change),max_shift=max(change)),by=.(selection,measure)])
write_precise(top,file.path(summary_dir,"scale_thresholds.tsv"))
signal <- read_pair_of_tables("class_sums",c("type","lib"),calls)
write_precise(signal,file.path(summary_dir,"scale_signal.tsv"))

# 23co04.3  Contrast mutant and control once per collection ----
# Ask about both the plotted denominator and the alternative fragment
# denominators, preserving the independent December input sensitivity.
by_date <- function(name) {
  columns <- names(fread(file.path(original,"trace",paste0(name,".tsv")),nrows=0L))
  read_pair_of_tables(name,c("scale","date"),setdiff(columns,c("scale","date")))
}
effects <- rbind(by_date("date_effects"),by_date("date_effects_dec_sensitivity"))
print(effects[date=="mean_over_dates" & change!=0])
print(effects[changed_sign==TRUE | changed_missing==TRUE])
write_precise(effects,file.path(summary_dir,"scale_effects.tsv"))

# 23co04.4  Check each selected region, respecting exact duplicates ----
# One analysis removes any overlapping call. A more stringent version
# excludes regions within 5 kb of outcome-dependent and other peak sets.
# Match the original input index within set as well as the coordinates.
old <- readRDS(file.path(original,"trace/eligibility.rds"))
new <- readRDS(file.path(revised,"trace/eligibility.rds"))
key <- c("set","index","chrom","start","end")
region <- paired_rows(old,new,key)
filters <- c("up","down","invariant","tested","ub_outcome","strict5","duplicate")
shifts <- rbindlist(lapply(filters,function(field) {
  d <- cbind(region$as_read[,..key],filter=field,
             as_read=region$as_read[[field]],workbook=region$workbook[[field]])
  d[,.(regions=.N,as_read=sum(as_read),workbook=sum(workbook),changed=sum(as_read!=workbook)),by=.(set,filter)]
}))
print(shifts[filter %in% c("tested","strict5")])
write_precise(shifts,file.path(summary_dir,"scale_filters.tsv"))
cat("Saved region, denominator and threshold changes in",summary_dir,"\n")
