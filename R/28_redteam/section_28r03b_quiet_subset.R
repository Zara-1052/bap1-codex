# 28_redteam/section_28r03b_quiet_subset.R
# Does removing gained peaks eliminate the offset within quiet chromatin itself?
# Unit    a 99th percentile learned from one adult bin population in one library
# Inputs  28r01 histograms and 28r02 readable autosome totals
# Outputs 28_redteam/tables/quiet_p99.tsv, quiet_offsets.tsv and background_fraction.tsv
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r03b_quiet_subset.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_redteam/gain_window.R")
out <- gain_results
lib_table <- fread(file.path(out,"claim1_gate_quantiles.tsv"),colClasses=list(character="date"))
chromosomes <- c(paste0("chr",1:19),"chrX")
histogram <- rbindlist(lapply(chromosomes,function(chr)
    readRDS(file.path(out,"bins",paste0(chr,".rds")))$distribution))
histogram <- histogram[,.(bins=sum(bins)),by=.(lib,height,lab,masked,up)]

# 28r03b.1  Match the population in the text of the review ----
# Its table excluded gains, active bins and flanks. That leaves quiet
# bins AND other labelled classes. Measure the quiet subset directly,
# keeping the ±1 kb gain expansion. Also remove X alone to see what
# the restriction to autosomes contributes before any class exclusion.
subset_percentile <- function(h) {
  ordered <- h[,.(bins=sum(bins)),by=height][order(height)]
  rank <- 1+.99*(sum(ordered$bins)-1)
  lower <- ordered$height[which(cumsum(ordered$bins)>=floor(rank))[1L]]
  upper <- ordered$height[which(cumsum(ordered$bins)>=ceiling(rank))[1L]]
  list(n=sum(ordered$bins),p99=lower+(rank-floor(rank))*(upper-lower))
}
quiet <- histogram[lab<=1L,subset_percentile(.SD),by=lib]
outside <- histogram[lab<=1L & !up,subset_percentile(.SD),by=lib]
auto <- histogram[lab<8L & !masked,subset_percentile(.SD),by=lib]
pooled <- rbindlist(list(quiet=quiet,quiet_outside_up=outside,lab_without_X=auto),idcol="set")
result <- merge(pooled,lib_table[,.(lib,date,genotype,T_readable_auto)],by="lib")
result[,log_scale:=log2(T_readable_auto/p99)]
effects <- result[,.(offset=mean(log_scale[genotype=="mut"])-mean(log_scale[genotype=="ctrl"])),
                  by=.(set,date)]
print(effects[,.(mean_offset=mean(offset),minimum=min(offset),maximum=max(offset)),by=set])
write_precise(result,file.path(out,"quiet_p99.tsv"))
write_precise(effects,file.path(out,"quiet_offsets.tsv"))

# 28r03b.2  Quantify the review's hypothetical background scenario ----
# Suppose the specific amount is unchanged. With control background
# fraction b, an imposed log2 offset d is compatible with that premise
# only when the mutant specific fraction equals (1-b)/2^d. There is
# no measurement here identifying b or establishing unchanged total.
control_background <- .30
offsets <- fread(file.path(out,"claim1_gate_offsets.tsv"))
d <- offsets[statistic=="lab_set_p99",offset_mean]
scenario <- data.table(control_background,offset=d,mutant_background=1-(1-control_background)/2^d,
                       proportional_loss=1-2^d)
print(scenario)
write_precise(scenario,file.path(out,"background_fraction.tsv"))
# 28r03b.3  Place all exclusions beside their own untreated population ----
# The control-defined exclusions in the published table also dropped X.
# The last row here is the additional intersection of quiet and outside-up.
support <- fread(file.path(out,"percentile_support.tsv"))[1L]
readable <- fread(file.path(out,"claim1_implied_offsets.tsv"))
lab_mean <- function(k) offsets[statistic==k,offset_mean]
mean_p99 <- function(k) readable[statistic==paste0(k,"_q0.99"),offset_mean]
lab_auto <- effects[set=="lab_without_X",mean(offset)]
quiet_out <- effects[set=="quiet_outside_up",mean(offset)]
reference <- data.table(
  population=c("lab","lab autosomes","lab autosomes","lab autosomes",
               "readable autosomes","readable autosomes","readable autosomes","quiet","quiet"),
  excluded=c("none","none","active and flank","active, flank, other ub",
             "none","gains","gains, active and flank","none","gains"),
  n=c(support$lab_set_p99,result[set=="lab_without_X",n[1L]],
      support$lab_set_autosomes_excl_ctrl_active_flank_p99,
      support$lab_set_autosomes_excl_ctrl_active_flank_ubother_p99,
      support$all,support$outside_up,support$outside_up_and_active,
      support$quiet,result[set=="quiet_outside_up",n[1L]]),
  offset=c(d,lab_auto,lab_mean("lab_set_autosomes_excl_ctrl_active_flank_p99"),
           lab_mean("lab_set_autosomes_excl_ctrl_active_flank_ubother_p99"),
           mean_p99("all"),mean_p99("outside_up"),mean_p99("outside_up_and_active"),
           mean_p99("quiet"),quiet_out))
reference[,fraction_removed:=1-offset/offset[excluded=="none"],by=population]
reference[,bins_removed:=n[excluded=="none"]-n,by=population]
print(reference)
write_precise(reference,file.path(out,"reference_sets.tsv"))
cat("Saved added quiet comparisons and an assumed background contrast in",out,"\n")
