# 45_acquisition/section_45k_directional_rates.R
# How often does the adult total differ by more than five points?
# Unit: a selected window, summarized as a frequency within a chromatin set.
# Inputs: 45i sums and event counts, with all four DNA discovery assignments.
# Outputs: 45_acquisition/tables/rates.tsv, rates_splits.tsv
# Working directory: research/R
# Rscript 45_acquisition/section_45k_directional_rates.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
data.table::setDTthreads(2L)
counts <- readRDS(file.path(tables,"reach_totals.rds"))
tests <- data.frame(group=c(rep("gain20",4),"loss20","gain20"),
       signal=c("both","k4_alone","ring_alone","both","ac_loss","ac_loss"),
       reference=c("neither","neither","neither","k4_alone","ac","ac"),
       event=c(rep("adult_down5",4),"adult_up5","adult_up5"))

# 1. A frequency counts eligible tiles once, even when adjacent. For a
# ratio require a positive event count after every chromosome omission.
frequencies <- function(rows,event) {
  x <- jack_totals(fill_autosomes(rows,c(event,"tiles")))
  stopifnot(all(x[,1]<=x[,2]))
  if (min(x)<=0) return(NULL)
  list(rate=x[,1]/x[,2],events=x[1,1],n=x[1,2])
}
example <- filter(counts,model=="main",group=="gain20",signal=="both",early==1,late==1)
print(frequencies(example,"adult_down5"))

# 2. Compare the same discovery split on both sides. Average the four
# dependent rates before forming a ratio and apply the jackknife to log RR.
groups <- split(counts,paste(counts$group,counts$model,counts$signal))
rows <- estimates <- list()
for (i in seq_len(nrow(tests))) for (model in unique(counts$model)) {
  spec <- data.frame(tests[i, ],model)
  first <- groups[[paste(spec$group,model,spec$signal)]]
  second <- groups[[paste(spec$group,model,spec$reference)]]
  if (is.null(first) || is.null(second)) next
  paired <- list()
  for (e in 1:2) for (a in 1:2) {
    query <- frequencies(first[first$early==e & first$late==a, ],spec$event)
    reference <- frequencies(second[second$early==e & second$late==a, ],spec$event)
    if (is.null(query) || is.null(reference)) next
    x <- query$rate
    y <- reference$rate
    paired[[paste(e,a)]] <- cbind(x,y,delta=x-y)
    rows[[length(rows)+1L]] <- data.frame(spec,early=e,late=a,case=query$events,n_case=query$n,
      control=reference$events,n_control=reference$n,rate_case=x[1],rate_control=y[1],
      difference=x[1]-y[1],relative=x[1]/y[1],row.names=NULL)
  }
  if (length(paired)!=4L) next
  average <- Reduce("+",paired)/4
  ratio <- average[,"x"]/average[,"y"]
  intervals <- genomic_interval(cbind(log_rr=log(ratio),delta=average[,"delta"]))
  estimates[[length(estimates)+1L]] <- data.frame(spec,case_fraction=average[1,"x"],
      comparison_fraction=average[1,"y"],delta=average[1,"delta"],
      delta_lo=intervals$lo[2],delta_hi=intervals$hi[2],RR=ratio[1],
      RR_lo=exp(intervals$lo[1]),RR_hi=exp(intervals$hi[1]),row.names=NULL)
}
rates <- bind_rows(estimates)
print(filter(rates,model=="main"))
write_precise(rates,file.path(tables,"rates.tsv"))
write_precise(bind_rows(rows),file.path(tables,"rates_splits.tsv"))
cat("Saved frequency differences and relative risks in",tables,"\n")
