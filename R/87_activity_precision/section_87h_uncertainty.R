# 87_activity_precision/section_87h_uncertainty.R
# Which corrections remain possible when a chromosome or collection is removed?
# Unit: one adjusted predictor and outcome in a measurement model.
# Inputs: 87g all fits, 87a and b predictor values.
# Outputs: 87_activity_precision/tables/{activity_summary,correction_support}.tsv
# Working directory: research/R
# Rscript 87_activity_precision/section_87h_uncertainty.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_precision/omission_intervals.R")
data.table::setDTthreads(1L)
data <- data.table::fread(file.path(activity_tables,"activity_error.tsv.gz"),na.strings="NA",data.table=FALSE)

# 1. Keep each chromosome and date label next to its slope. A failed
# covariance estimate cannot be treated as a zero effect or dropped.
first <- filter(data,model=="peak",method=="repeat",target=="T_mid",term=="U")
print(select(first,omit,n,min_eigen,valid,slope))
summary <- summarize_omissions(data)
print(summary %>% filter(model=="peak",method=="repeat",startsWith(target,"T_")) %>%
      select(term,target,slope,slope_lo,slope_hi,slope_date_min,slope_date_max))
write_precise(summary,file.path(activity_tables,"activity_summary.tsv"))

# 2. Count incompatible outcomes once per specification. Distinguish
# a negative variance, a nonpositive eigenvalue and a failure limited
# to the deletion diagnostics.
support <- summary %>% distinct(model,method,target,n,valid,min_eigen,condition,genome_ok,datetests,date_ok) %>%
    group_by(model,method,n) %>% summarise(outcomes=n(),valid=sum(valid),
      complete=sum(genome_ok==19L),dates_tested=max(datetests),all_dates=if (any(datetests>0)) sum(date_ok==datetests) else NA_integer_,
      .groups="drop")
print(filter(support,method=="repeat"))
write_precise(support,file.path(activity_tables,"correction_support.tsv"))
cat(nrow(summary),"coefficients in",activity_tables,"\n")
