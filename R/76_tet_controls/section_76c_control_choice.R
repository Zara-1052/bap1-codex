# 76_tet_controls/section_76c_control_choice.R
# How much of the apparent difference is sensitive to pooling and clipping?
# Unit: a shared region, dyad occurrence or observed molecule.
# Inputs: 76b technical summaries and 72a chromosome resamples.
# Outputs: 76_tet_controls/tables/technical.tsv.gz, center_example.tsv
# and technical_breakdown.tsv
# Working directory: research/R
# Rscript 76_tet_controls/section_76c_control_choice.R

suppressPackageStartupMessages(library(dplyr))
source("76_tet_controls/technical_effects.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
counts <- technical_input()
draws <- rbind(observed=rep(1,19L),pc_draws())
key <- c(technical_keys,"chrom","window")
stopifnot(!anyDuplicated(counts[key]))

# 1. Compare WT1 and WT2 at exactly the same places. The primary
# display requires all six assays on a dyad and gives equal weight
# to anchors with both windows. The R1 or R2 choice is per strand.
late <- counts %>% filter(mode=="r1_or_r2",layer=="dyad",control=="both",support=="six",
                       group=="pc_late",weight=="region",window=="core")
print(head(select(late,chrom,n,elements,tk_h,wt1_h,wt2_h,wt_h)))
core <- technical_rates(late,draws)
center <- technical_intervals(core)
print(filter(center,signal %in% c("delta_h_wt1","delta_h_wt2","delta_h_mean",
                  "delta_h","delta_clip","delta_pub","wt2_minus_wt1_h")))
write_precise(center,file.path(control_tables,"center_example.tsv"))

# 2. A missing chromosome has no observations. Select available
# measurements first so that padding its count with zero cannot
# create an apparent second WT measurement in a pooled comparison.
# This also prevents inapplicable duplicate sensitivities on R2.
effects <- technical_contrasts(counts,draws,select_first=TRUE)
stopifnot(all(is.finite(effects$estimate)))
print(count(effects,control,support,mode))
write_precise(effects,file.path(control_tables,"technical.tsv.gz"))

# 3. Separate the difference attributable to clipping in these reads
# from the remaining gap. The residual can involve other alignment,
# depth, pooling and processing choices in the deposited experiment.
# Intervals are calculated for each paired difference directly.
fields <- c("delta_pub","delta_h","delta_clip","d_clip_minus_signed",
            "d_pub_minus_clip","d_pub_minus_signed")
decomposition <- effects %>% filter(mode=="r1_or_r2",layer=="dyad",weight=="region",
            control=="both",support=="six",group %in% c("pc_late","pc_early","long_both"),
            signal %in% fields) %>% select(group,window,n,regions,signal,estimate) %>%
            tidyr::pivot_wider(names_from=signal,values_from=estimate)
print(as.data.frame(decomposition))
stopifnot(all(abs(decomposition$d_clip_minus_signed+decomposition$d_pub_minus_clip-
                     decomposition$d_pub_minus_signed)<1e-10))
write_precise(decomposition,file.path(control_tables,"technical_breakdown.tsv"))
cat(nrow(effects),"technical estimates under",control_tables,"\n")
