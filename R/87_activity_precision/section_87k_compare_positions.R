# 87_activity_precision/section_87k_compare_positions.R
# Does the whole-peak relationship persist after measuring local activity?
# Unit: one partial coefficient in a peak or regional measurement model.
# Inputs: 87h primary summaries, 87j full and omitted estimates.
# Outputs: 87_activity_precision/tables/{activity_bands_summary,local_U,
#          shared_estimates}.tsv
# Working directory: research/R
# Rscript 87_activity_precision/section_87k_compare_positions.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_precision/omission_intervals.R")
data.table::setDTthreads(1L)
records <- data.table::fread(file.path(activity_tables,"activity_bands.tsv.gz"),na.strings="NA",data.table=FALSE)
main <- data.table::fread(file.path(activity_tables,"activity_error.tsv.gz"),na.strings="NA",data.table=FALSE)
key <- c("model","method","target","term","omit")

# 1. Both fits include the same between-date estimator in seven
# specifications. Appending the within-day deviations to the matrix
# must not change the results common to both analyses.
base <- filter(records,model %in% main$model,method=="repeat")
shared <- base %>% select(all_of(key),valid,slope) %>%
   left_join(select(main,all_of(key),initial=valid,original=slope),by=key,relationship="one-to-one") %>%
   mutate(change=slope-original)
stopifnot(nrow(shared)==nrow(base),all(shared$initial==shared$valid),
          identical(is.na(shared$slope),is.na(shared$original)),max(abs(shared$change),na.rm=TRUE)<1e-7)
write_precise(shared,file.path(activity_tables,"shared_estimates.tsv"))

# 2. Keep each alternative even when invalid. An interval requires
# all 19 omissions to be admissible. Target T_shape is core minus
# outer in the same peak. The sign compares the two positions.
summary <- summarize_omissions(records,band_test=TRUE)
selected <- summary %>% filter(model %in% c("peak","plus_mid","plus_outer","local","local_only","also_U"),
                       term=="U",target %in% c("T_core","T_mid","T_outer","T_shape"))
print(filter(selected,model %in% c("peak","local"),method=="repeat") %>%
    select(model,target,partial_r,slope,slope_lo,slope_hi,n_valid))
print(summary %>% filter(model %in% c("grid","extra"),target=="T",term=="U") %>%
    select(model,method,min_eigen,valid,n_valid,partial_r))
write_precise(summary,file.path(activity_tables,"activity_bands_summary.tsv"))
write_precise(selected,file.path(activity_tables,"local_U.tsv"))
cat(nrow(shared),"overlapping checks and",nrow(summary),"conditional summaries in",activity_tables,"\n")
