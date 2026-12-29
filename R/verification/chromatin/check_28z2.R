# verification/chromatin/check_28z2.R
# New display. Compare individual library, date and model values
# against the underlying historical estimates with the 28v–w bounds.
# Working directory: research/R
# Rscript verification/chromatin/check_28z2.R
source("verification/chromatin/compare_tables.R")
plots <- "28_spike/tables/plots"
old <- "../investigations/ub_composition/spike/results/expansion"
read <- function(name) fread(file.path(old,paste0(name,".tsv")))
library <- fread(file.path(plots,"library_points.tsv"))
stopifnot(all(library$x==library$log2_mouse_over_ecoli),!anyDuplicated(library,by=c("x","y")))
compare_tables("28_calibration_points",library[,.(library,mark,collection_date,genotype,x)],
     read("per_library_log2")[,.(library,mark,collection_date,genotype,x=log2_mouse_over_ecoli)],
            "library","x",1e-12)
dates <- fread(file.path(plots,"individual_dates.tsv"))
compare_tables("28_calibration_dates",dates[,!"y"],read("date_differences"),c("mark","collection_date"),
     c("ctrl_mean","mut_mean","diff_log2_mut_minus_ctrl","ratio"),1e-12)
d <- read("mark_summary")
t <- read("genotype_fit_date_adjusted")
prior <- rbind(d[,.(mark,unit="date",mean=date_mean_diff_log2,lo=date_diff_ci95_lo,hi=date_diff_ci95_hi)],
               d[,.(mark,unit="suffix_pair",mean=pair_mean_diff_log2,lo=pair_ci95_lo,hi=pair_ci95_hi)],
               t[,.(mark,unit="date_adjusted_model",mean=genotype_log2,lo,hi)])
current <- fread(file.path(plots,"intervals.tsv"))
compare_tables("28_calibration_models",current[,!"y"],prior,c("mark","unit"),
     c("mean","lo","hi"),1e-10,thresholds=list(mean=0,lo=0,hi=0))
region <- fread(file.path(plots,"target.tsv"))
stopifnot(all(abs(2^c(region$low,region$high)-c(1.10,1.15))<1e-14),
   !anyDuplicated(current$y),all(current[mark=="H2AK119ub",y]>=region$bottom),
   all(current[mark=="H3K27me1",y]<region$bottom))
cat("Target scale and all 32 plotted observations or estimates checked.\n")
