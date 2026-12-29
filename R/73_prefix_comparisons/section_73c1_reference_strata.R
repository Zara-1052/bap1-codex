# 73_prefix_comparisons/section_73c1_reference_strata.R
# Are the four sets of observations drawn from comparable CpGs?
# Unit: a first R1 event with measured P7 and WT opposite strands.
# Inputs: 69i calls, 71d reference dyads and 73a panel assignments.
# Outputs: 73_prefix_comparisons/tables/eligible_events.rds,
# exclusions.tsv and baseline_by_channel.tsv
# Working directory: research/R
# Rscript 73_prefix_comparisons/section_73c1_reference_strata.R

suppressPackageStartupMessages(library(dplyr))
source("73_prefix_comparisons/prefix_rates.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
targets <- c("pc_late","pc_late_distal","pc_early","pc_late_p7_0","pc_late_p7_2",
          "pc_both_p7_2_distal","long_both","long_neither","DMV","gc_late_pc_late","pc_late_isolated")
density_breaks <- c(3L,6L,10L)

# 1. Keep both internal match lengths available. The first event
# was determined across 40-base matches in the Q20 stream. A later
# 64-base match cannot replace it in the strict sensitivity.
eligibility <- function(assay) {
  sites <- prefix_data(assay)
  assigned <- prefix_membership(assay)
  hit <- which(assigned$lookup$group %in% targets)
  panel <- rep(hit,lengths(assigned$events[hit]))
  event <- unlist(assigned$events[hit],use.names=FALSE)
  fields <- c("chr","pos","y","strict","first","wtopps","wtoppm","p7opps","p7oppm")
  x <- data.frame(channel=assay,event=event-1L,assigned$lookup[panel,c("group","window")],
                  sites[event,fields],row.names=NULL)
  x <- x %>% mutate(exclusion=case_when(first!=1L~"repeated start",
              !is.finite(wtopps)~"no adult WT",!is.finite(p7opps)~"no P7",TRUE~"eligible"))
  counts <- count(x,channel,group,window,strict,exclusion)
  keep <- x %>% filter(exclusion=="eligible") %>% select(-exclusion,-first)
  stopifnot(all(is.finite(keep$wtoppm)),all(is.finite(keep$p7oppm)))
  list(counts=counts,events=keep)
}
tkOx <- eligibility("tkOx")
print(filter(tkOx$counts,group=="pc_late",window=="core"))
channels <- c(list(tkOx),lapply(prefix_labels[-1],eligibility))
events <- bind_rows(lapply(channels,"[[","events"))
exclusions <- bind_rows(lapply(channels,"[[","counts"))
write_precise(exclusions,file.path(prefix_tables,"exclusions.tsv"))

# 2. Density uses all reference dyads within 100 bp on either side.
# The other two digits are S and M on the opposite strand, each
# divided at 0.15, 0.50 and 0.85. A boundary value enters the higher bin.
events$cpd <- NA_integer_
for (i in seq_along(chromosomes)) {
  reference <- pc_support(chromosomes[i])$pos
  id <- which(events$chr==i)
  events$cpd[id] <- density_band(events$pos[id],reference,density_breaks)
}
events <- events %>% mutate(
      p7_bin=16L*cpd+4L*fraction_band(p7opps)+fraction_band(p7oppm),
      wt_bin=16L*cpd+4L*fraction_band(wtopps)+fraction_band(wtoppm),
      ch=match(channel,prefix_labels),
      wt=if_else(endsWith(channel,"Ox"),wtoppm,wtopps),
      p7=if_else(endsWith(channel,"Ox"),p7oppm,p7opps))
stopifnot(all(events$p7_bin %in% 0:63),all(events$wt_bin %in% 0:63))
print(head(filter(events,group=="pc_late",window=="core"),3))
saveRDS(events,file.path(prefix_tables,"eligible_events.rds"))

# 3. Compare the baseline distribution across assays *before*
# subtracting the two channel means. The same WT reference can
# have quite different average S at the positions each run sampled.
baseline <- events %>% group_by(group,window,channel) %>%
  summarise(n=n(),n_strict=sum(strict),p7_s=100*mean(p7opps),wt_s=100*mean(wtopps),
            wt_s_strict=100*mean(wtopps[strict]),.groups="drop")
print(filter(baseline,group=="pc_late"))
write_precise(baseline,file.path(prefix_tables,"baseline_by_channel.tsv"))
cat(nrow(events),"eligible event assignments saved in",prefix_tables,"\n")
