# 28_redteam/section_28r03_date_offsets.R
# What genotype difference would equalizing a chosen percentile induce?
# Unit    a mutant versus control contrast within collection date, then a mean over dates
# Inputs  28r02 distributions and 28_spike/tables/expansion/date_differences.tsv
# Outputs 28_redteam/tables/claim1_*offsets.tsv, spike_gaps.tsv and scale_sensitivity.tsv
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r03_date_offsets.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_redteam/gain_window.R")
out <- gain_results
lab <- fread(file.path(out,"claim1_gate_quantiles.tsv"),colClasses=list(character="date"))
autosomes <- fread(file.path(out,"claim1_track_quantiles.tsv"),colClasses=list(character="date"))
spike <- fread("28_spike/tables/expansion/date_differences.tsv",colClasses=list(character="collection_date"))

# 28r03.1  Calculate a scale contrast before changing the set of bins ----
# T is the total track height over all readable autosomal bins. If N is
# fixed across libraries, a measurement in units of N contains T/N times
# the share in units of T. Compare these log2 multipliers within date.
p99 <- lab[,.(lib,date,genotype,log_scale=log2(T_readable_auto/lab_set_p99))]
print(p99)
per_date <- function(x,name) {
  x[,.(delta=mean(log_scale[genotype=="mut"])-mean(log_scale[genotype=="ctrl"])),
    by=date][order(date)][,statistic:=name]
}
print(per_date(p99,"lab_set_p99"))
offset <- function(table,totals,statistics) {
  pieces <- lapply(statistics,function(field) {
    d <- table[,.(date,genotype)]
    d[,log_scale:=log2(totals/table[[field]])]
    per_date(d,field)
  })
  rbindlist(pieces)
}
by_statistic <- function(rows) {
  wide <- dcast(rows,statistic~date,value.var="delta")
  means <- rows[,.(offset_mean=mean(delta)),by=statistic]
  merge(means,wide,by="statistic",sort=FALSE)
}

# 28r03.2  Separate the two meanings of the total in the archived tables ----
# The lab table first asks for the *observed* total difference. The
# readable-population table ends with the contrast after equalizing T
# itself. The latter is exactly zero for every date.
lab_total <- lab[,.(date,genotype,log_scale=log2(T_readable_auto))]
actual <- per_date(lab_total,"log2 total (lab offset)")
lab_offsets <- offset(lab,lab$T_readable_auto,grep("p99$",names(lab),value=TRUE))
gate <- by_statistic(rbind(actual,lab_offsets))
print(gate)
write_precise(gate,file.path(out,"claim1_gate_offsets.tsv"))
other <- offset(autosomes,autosomes$T,c(grep("_q",names(autosomes),value=TRUE),"T"))
readable <- by_statistic(other)
setnames(readable,sort(unique(other$date)),paste0("d",0:3))
print(readable[grepl("q0.99$",statistic)])
write_precise(readable,file.path(out,"claim1_implied_offsets.tsv"))

# 28r03.3  Compare control classes and the post-selection exclusions ----
# Keeping the two baseline percentages distinct matters. Only the lab
# population includes X. The separate analysis of gain exclusions first
# switches to readable autosomes. A cutoff can also reverse the sign.
sensitivity <- rbind(gate[,.(population="lab",statistic,offset_mean)],
                     readable[,.(population="readable",statistic,offset_mean)])
sensitivity[,fraction_removed_from_lab:=1-offset_mean/mean(actual$delta)]
sensitivity[population=="readable",fraction_removed_from_same_support:=
              1-offset_mean/offset_mean[statistic=="all_q0.99"]]
print(sensitivity[grepl("p99$|q0.99$",statistic)])
write_precise(sensitivity,file.path(out,"scale_sensitivity.tsv"))

# 28r03.4  Compare the four dates to the bacterial carry-over reference ----
# Pair the two estimates from each collection before taking their t ratio.
# Both numbers depend on assumptions about input and recovery. Four
# collections cannot identify a common absolute molecular scale.
gaps <- merge(actual[,.(date,lab=delta)],
       spike[mark=="H2AK119ub",.(date=collection_date,mouse_over_bacteria=diff_log2_mut_minus_ctrl)],
       by="date")
stopifnot(nrow(gaps)==4L,!anyDuplicated(gaps$date))
gaps[,difference:=mouse_over_bacteria-lab]
print(gaps)
comparison <- gaps[,.(mean_gap=mean(difference),t=mean(difference)*sqrt(.N)/sd(difference),df=.N-1L)]
print(comparison)
write_precise(gaps,file.path(out,"spike_gaps.tsv"))
write_precise(comparison,file.path(out,"spike_summary.tsv"))
cat("Saved date-level scale comparisons in",out,"\n")
