# 87_activity_history/section_87t09_library_omissions.R
# Could one collection date or one library explain the changes?
# Unit: an age or interaction effect after deleting an entire sampling unit.
# Inputs: 87t04 sample labels and 87t07 within-library measurements.
# Outputs: tables/leave_one_out.tsv, omission_ranges.tsv and verifier_loo.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t09_library_omissions.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("87_activity_history/age_effects.R")
samples <- read.delim(file.path(history_tables,"ac_samples.tsv"))
values <- read.delim(file.path(history_tables,"library_values.tsv"))
main <- values %>% filter(filter=="unique",grepl("late_early|minus_Zhao",analysis))

# 1. Deleting an individual can unbalance a collection. Rebuild its
# design matrix even if the unadjusted estimate changes very little.
# Deleting a date removes all its libraries from that age.
dates <- sort(unique(samples$collection))
drop <- data.frame(dropped=c(samples$sample,dates),
                   kind=rep(c("library","collection"),c(nrow(samples),length(dates))))
omit <- function(x) {
  stopifnot(identical(x$sample,samples$sample))
  bind_rows(lapply(seq_len(nrow(drop)),function(i) {
    id <- drop$dropped[i]
    keep <- if (drop$kind[i]=="library") samples$sample!=id else samples$collection!=id
    estimate <- age_effects(x$value[keep],samples[keep,])
    data.frame(dropped=id,kind=drop$kind[i],estimate)
  }))
}
omissions <- main %>% group_by(filter,analysis,estimator) %>% group_modify(~omit(.x)) %>% ungroup()
ranges <- omissions %>% group_by(kind,analysis,estimator,term,adjust) %>%
    summarize(min_delta=min(delta),max_delta=max(delta),min_df=min(df),
              includes_zero=sum(lo<=0 & hi>=0),deletions=n(),.groups="drop")
print(filter(ranges,adjust=="collection",estimator=="RoM"))
write_precise(omissions,file.path(history_tables,"leave_one_out.tsv"))
write_precise(ranges,file.path(history_tables,"omission_ranges.tsv"))

# 2. A second review reloaded five-significant-digit ratios for the
# Frank peak panel. Its direct history comparison still used unrounded
# counts and weights. Preserve both starting points.
review <- function(analysis_name,series,round_input) {
  x <- main %>% filter(analysis==analysis_name,estimator=="RoM")
  if (round_input) x$value <- as.numeric(sprintf("%.5g",x$value))
  e <- omit(x) %>% filter(kind=="library",adjust=="collection")
  adult <- filter(e,term=="adult")
  p12 <- filter(e,term=="P12")
  d <- filter(e,term=="interaction")
  stopifnot(all(adult$dropped==d$dropped),all(d$dropped==p12$dropped))
  data.frame(series,dropped=adult$dropped,P12=p12$delta,adult=adult$delta,
             adult_lo=adult$lo,adult_hi=adult$hi,interaction=d$delta,int_lo=d$lo,int_hi=d$hi)
}
reloaded <- bind_rows(review("frank_late_early","frank_RoM",TRUE),
                      review("history_all_measured_Frank_minus_Zhao","history_direct_RoM",FALSE))
write_precise(reloaded,file.path(history_tables,"verifier_loo.tsv"))
cat("Saved",nrow(omissions),"omission estimates and",nrow(reloaded),"review contrasts in",history_tables,"\n")
