# 23_peak_coordinates/section_23co06_gain_window.R
# How sensitive is the upper-tail result to the exact ±1 kb gain interval?
# Unit    one library, 50 bp bin population and within-date log2 multiplier
# Inputs  28r01–03b under the original, start-only and half-open 1 kb rules
# Outputs exclusion counts, threshold composition, offset and date changes for both steps
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co06_gain_window.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "28_redteam"
original <- file.path(study,"tables")
revised <- file.path(out,study)
literal <- file.path(out,"28_redteam_half_open")

# 23co06.1  Start with an empirical percentile and its support ----
# The original archived program used [start−1000, end+1001). The
# workbook start fix restores the omitted first base. A second change
# ends the 1 kb extension before the first base outside that window.
# A revised number of bins need not change a tied percentile.
locations <- list(as_read=original,start_only=revised,both=literal)
support <- rbindlist(lapply(locations,function(directory)
    fread(file.path(directory,"reference_sets.tsv"))),idcol="interval")
print(support[excluded=="gains",.(interval,population,n,bins_removed,offset)])
write_precise(support,file.path(summary_dir,"gain_window_populations.tsv"))

# 23co06.2  Check the top percentile and the quiet subset separately ----
# The tail uses the observed H2AK119ub gains. Its fraction inside the
# selection can change even if the cutoff itself does not move.
window_changes <- function(left,right,name,keys,fields) {
  old <- fread(file.path(left,paste0(name,".tsv")))
  new <- fread(file.path(right,paste0(name,".tsv")))
  measurement_changes(old,new,keys,fields)
}
top <- distribution <- dates <- quiet <- list()
steps <- c("restore_start","exclude_extra_end")
for (i in 1:2) {
  left <- locations[[i]]
  right <- locations[[i+1L]]
  id <- steps[i]
  top[[id]] <- window_changes(left,right,"claim1_top1pct_composition","lib",c("thr","up_frac"))
  quiet[[id]] <- window_changes(left,right,"quiet_p99",c("lib","set"),c("n","p99","log_scale"))
  distribution[[id]] <- window_changes(left,right,"reference_sets",c("population","excluded"),
                                      c("n","bins_removed","offset","fraction_removed"))

  # Keep all four collection dates. Here d0 through d3 follow the
  # chronological labels from 28r03. Keep the mean as a separate row.
  dates[[id]] <- window_changes(left,right,"claim1_implied_offsets","statistic",
                                c("offset_mean",paste0("d",0:3)))
}
tail_composition <- rbindlist(top,idcol="step")
print(tail_composition[measure=="up_frac",.(changed=sum(change!=0),max_change=max(abs(change))),by=step])
write_precise(tail_composition,file.path(summary_dir,"gain_window_top.tsv"))
write_precise(rbindlist(quiet,idcol="step"),file.path(summary_dir,"gain_window_quiet.tsv"))
write_precise(rbindlist(distribution,idcol="step"),file.path(summary_dir,"gain_window_exclusions.tsv"))
offsets <- rbindlist(dates,idcol="step")
print(offsets[change!=0])
write_precise(offsets,file.path(summary_dir,"gain_window_offsets.tsv"))
cat("Saved two comparisons of the 1 kb rule in",summary_dir,"\n")
