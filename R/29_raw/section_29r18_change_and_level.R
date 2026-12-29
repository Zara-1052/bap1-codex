# 29_raw/section_29r18_change_and_level.R
# How often does a significant H3K27me3 gain still leave the mutant below a reference level?
# Unit    a control-active window, including windows omitted from a fitted model
# Inputs  29r14 benchmark tests and 29r16 date-adjusted primary models and raw counts
# Outputs 29_raw/tables/precision/ site and reference classifications, denominators and chromosome rate limits
# From research/R in mariner_env run
# Rscript 29_raw/section_29r18_change_and_level.R

library(data.table)
setDTthreads(1L)
source("29_raw/me3_states.R")
out <- raw_space
ages <- strsplit(Sys.getenv("BAP1_ME3_AGE","early,adult"),",",fixed=TRUE)[[1L]]
stopifnot(all(ages %in% age_sets))

# 29r18.1  Compare both the measured levels and fitted endpoint to the benchmark ----
# 'ref_enter' uses condition means of per-library reference ratios.
# 'above' additionally requires the one-sample model to distinguish
# the mutant endpoint statistically from the benchmark. An untested
# endpoint is distinct from a tested but uncertain comparison.
classify_endpoint <- function(panel,tests) {
  y <- copy(panel$sites)
  cutoff_value <- unique(tests$cutoff)
  comparison <- unique(tests$reference)
  stopifnot(length(cutoff_value)==1L,length(comparison)==1L,!anyDuplicated(tests$landmark))
  reference <- if (comparison=="primary") "median_ref" else "median_disjoint"
  signal <- sweep(panel$counts,2L,panel$scales[[reference]],"/")
  before <- signal[,c(1,3,5,7)]
  after <- signal[,c(2,4,6,8)]
  i <- match(y$landmark,tests$landmark)
  y[,level:=tests$level[i]]
  y[,endpoint_fdr:=tests$FDR[i]]
  y[,cutoff:=cutoff_value]
  y[,ref_ctrl:=ordered_mean(before)]
  y[,ref_mut:=ordered_mean(after)]
  y[,ref_mut_low4:=apply(after,1L,max)<cutoff]
  y[,ref_mut_high4:=apply(after,1L,min)>=cutoff]
  y[,ref_high:=ref_mut>=cutoff]
  y[,ref_enter:=ref_ctrl<cutoff & ref_high]
  y[,ref_leave:=ref_ctrl>=cutoff & !ref_high]
  both <- function(x) cbind(rowMeans(x[,1:2]),rowMeans(x[,3:4]))
  y[,ref_enter_both:=rowSums(both(before)<cutoff & both(after)>=cutoff)==2L]
  y[,untested:=is.na(level)]
  y[,below:=!untested & endpoint_fdr<.05 & level<cutoff]
  y[,above:=!untested & endpoint_fdr<.05 & level>cutoff]
  y[,uncertain:=!untested & endpoint_fdr>=.05]
  stopifnot(y[,all(below+above+uncertain+untested==1L)])
  y[,gain_below:=gain & below]
  y[,large_gain_below:=large_gain & below]
  y[,gain_above:=gain & above]
  y[,negative_both_below:=negative_both & below]
  y[,positive_both_below:=positive_both & below]
  y
}

# 29r18.2  Preserve all four benchmarks for each fragment definition ----
# Report every subgroup. Only the primary tenth percentile contributes
# to the summit handoff tables and the benchmark event-rate comparisons.
for (age in ages) {
  prefix <- paste0("raw_",age,"_")
  fitted <- raw_table(age,"level.tsv.gz")
  estimates <- rates <- list()
  for (method in count_modes) {
    panel <- readRDS(file.path(out,paste0(prefix,"depth_",method,".rds")))
    rules <- unique(fitted[mode==method,.(reference,quantile)])[order(reference,quantile)]
    for (i in seq_len(nrow(rules))) {
      rule <- rules[i]
      z <- fitted[mode==method & reference==rule$reference & quantile==rule$quantile]
      d <- classify_endpoint(panel,z)
      info <- data.table(mode=method,reference=rule$reference,q=rule$quantile)
      totals <- panel_summary(d,age,c(change_flags,endpoint_flags))
      estimates[[length(estimates)+1L]] <- cbind(totals,info)
      if (rule$reference=="primary" && rule$quantile==.1) {
        print(totals[group %in% c("primary","primary_new_peak","primary_held"),
                  .(group,n,n_tested,gain,gain_below,above,below,uncertain,untested,ref_enter)])
        test <- panel_rates(d,c("ref_enter","ref_enter_both","above","below","ref_mut_low4","gain_below"))
        test[,c("mode","scale"):=list(method,"benchmark")]
        rates[[method]] <- test
        # Use the original eight significant digits for the later
        # age analysis. The RDS preserves the full-precision table.
        saveRDS(d,file.path(out,paste0(prefix,"site_",method,".rds")))
        write_precise(d,file.path(out,paste0(prefix,"site_",method,".tsv.gz")),digits=8L)
      }
    }
  }
  all_rates <- rbind(fread(file.path(out,paste0(prefix,"change_rates.tsv"))),rbindlist(rates))
  write_precise(all_rates,file.path(out,paste0(prefix,"rates.tsv")))
  write_precise(rbindlist(estimates),file.path(out,paste0(prefix,"level_summary.tsv")))
}
cat("Saved tests of change versus endpoint abundance in",out,"\n")
