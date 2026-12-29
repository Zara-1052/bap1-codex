# 74_tet_reads/historical/section_74d2_truncation.R
# How did a constant weight make one fewer observation appear in the archive?
# Unit: a group, window and contrast in the original six-channel analysis.
# Inputs: 74b bin totals, 72a draws and 74d corrected stratum comparisons.
# Outputs: 74_tet_reads/historical/{stratum_contrasts,count_changes}.tsv.gz
# Working directory: research/R
# Rscript 74_tet_reads/historical/section_74d2_truncation.R

suppressPackageStartupMessages(library(dplyr))
source("74_tet_reads/matched_strata.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
historical <- file.path(direct_root,"historical")
bins <- direct_sums("bins")
draws <- rbind(observed=rep(1,19L),pc_draws())
comparisons <- comparison_groups()

# 1. When all observations in an assay have weight w, the ratio
# (n*w)^2 / (n*w^2) equals n. Truncating the computed ratio just
# below an integer loses an observation. Replay this conversion.
old <- list()
for (mode in direct_modes) {
  d <- bins[bins$mode==mode, ]
  panels <- split(d,list(d$group,d$window),drop=TRUE)
  for (method in c("none","density","p7")) {
    replay <- matched_profiles(panels,method,draws,comparisons,historical=TRUE)
    old[[paste(mode,method)]] <- data.frame(mode,kind="stratum",replay$effects)
  }
}
previous <- bind_rows(old)
write_precise(previous,file.path(historical,"stratum_contrasts.tsv.gz"))

# 2. Carry the correction into spatial and between-class differences.
# Check the point estimates, the 50-observation interval rule and
# both endpoints. Preserve every affected row, including repeated
# uses of the same count in different contrasts.
new <- data.table::fread(file.path(direct_tables,"stratum_contrasts.tsv.gz"),
             data.table=FALSE,na.strings="NA")
keys <- c("mode","kind","support","group","window","subtract","contrast","mark")
changes <- full_join(previous,new,by=keys,suffix=c("_original","_corrected"),relationship="one-to-one") %>%
  mutate(change=n_corrected-n_original,crosses_50=n_corrected>=50 & n_original<50,
         point_delta=value_corrected-value_original,
         interval_added=is.na(lo_original) & !is.na(lo_corrected),
         lower_delta=lo_corrected-lo_original,upper_delta=hi_corrected-hi_original)
stopifnot(!anyNA(changes$change),all(changes$change %in% 0:1))
print(count(changes,change,crosses_50,interval_added))
print(summarise(changes,across(c(point_delta,lower_delta,upper_delta),~max(abs(.x),na.rm=TRUE))))
affected <- filter(changes,change!=0)
print(head(affected[c(keys,"n_original","n_corrected")]))
write_precise(affected,file.path(historical,"count_changes.tsv.gz"))
cat(nrow(affected),"changed reported counts under",historical,"\n")
