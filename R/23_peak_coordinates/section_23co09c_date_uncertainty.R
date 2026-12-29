# 23_peak_coordinates/section_23co09c_date_uncertainty.R
# Does changing the reference peaks alter uncertainty across dates or the displayed interpretation?
# Unit    one scale method by mark or one displayed class and method
# Inputs  24np through 24nx date intervals, benchmark and plotted effects across coordinate rules
# Outputs date intervals, heatmap labels, low-depth sensitivity and prior correction effects
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co09c_date_uncertainty.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "24_normalization"
original <- file.path(study,"tables")
revised <- file.path(out,study)

# 23co09c.1  Pair a method only with the same assay and support ----
# A date is the independent unit of the t interval in the report.
# Preserve the missing interval for a constant offset. A signal
# direction is more sensitive to scale than an interval end near zero.
intervals <- labels <- thinning <- list()
for (mode in c("initial","exact")) {
  folder <- if (mode=="initial") "." else "exact"
  a <- fread(file.path(original,folder,"date_intervals.tsv"))
  b <- fread(file.path(revised,folder,"date_intervals.tsv"))
  dates <- paired_rows(a,b,c("method","mark","n"))
  interval <- dates$as_read[,.(mark,method,n,as_read=mean,lower_before=lower,upper_before=upper)]
  interval[,workbook:=dates$workbook$mean]
  interval[,lower_after:=dates$workbook$lower]
  interval[,upper_after:=dates$workbook$upper]
  interval[,change:=workbook-as_read]
  interval[,zero_before:=lower_before<=0 & upper_before>=0]
  interval[,zero_after:=lower_after<=0 & upper_after>=0]
  intervals[[mode]] <- interval

  # 23co09c.2  Preserve printed labels as well as unrounded values ----
  path <- file.path(folder,"plot/classes.tsv")
  cells <- paired_rows(fread(file.path(original,path),colClasses=list(character="label")),
                       fread(file.path(revised,path),colClasses=list(character="label")),
                       c("method","class","x","y"))
  display <- cells$as_read[,.(method,class,x,y,as_read=effect,label_before=label)]
  display[,workbook:=cells$workbook$effect]
  display[,label_after:=cells$workbook$label]
  labels[[mode]] <- display
  path <- file.path(folder,"depth_stability_summary.tsv")
  first <- fread(file.path(original,path))
  last <- fread(file.path(revised,path))
  thinning[[mode]] <- measurement_changes(first,last,"method",setdiff(names(first),"method"))
}
reported <- rbindlist(intervals,idcol="support")
plot <- rbindlist(labels,idcol="support")
low <- rbindlist(thinning,idcol="support")
print(reported[zero_before!=zero_after | sign(as_read)!=sign(workbook)])
print(plot[label_before!=label_after])
print(low[measure=="shift_at_low_depth" & change!=0])
write_precise(reported,file.path(summary_dir,"normalization_date_intervals.tsv"))
write_precise(plot,file.path(summary_dir,"normalization_heatmap.tsv"))
write_precise(low,file.path(summary_dir,"normalization_thinning.tsv"))

# 23co09c.3  Separate changes to the effect of a prior correction ----
# Earlier 24nw results already quantified registration and exact
# eligibility. Compare that calculation itself under the two start rules.
path <- "exact/calls_by_mark.tsv"
prior <- measurement_changes(fread(file.path(original,path)),fread(file.path(revised,path)),
           c("mark","method","design"),c("calls","signs","max_logFC","size_change"))
print(prior[measure=="calls" & change!=0])
write_precise(prior,file.path(summary_dir,"normalization_prior_corrections.tsv"))
cat("Saved collection intervals and display differences in",summary_dir,"\n")
