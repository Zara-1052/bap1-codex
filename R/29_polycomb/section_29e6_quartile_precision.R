# 29_polycomb/section_29e6_quartile_precision.R
# Does a fractional quartile boundary alter the forecast population?
# Unit    an eligible H2AK119ub gain, especially those at the lower H3K27me1 cutoff
# Inputs  29e3 and 29e4 with default and double BAP1_QUARTILE_SCALE, 29d1 matched signals
# Outputs 29_polycomb/tables/matching/ quartile membership, estimate and interval differences
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29e6_quartile_precision.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/site_matching.R")
out <- match_root
alternative <- file.path(out,"double_bounds")
scopes <- c("training","holdout","all")
if (!dir.exists(alternative)) stop("Repeat 29e3 and 29e4 with BAP1_QUARTILE_SCALE=double")

# 29e6.1  Inspect points whose assignment depends on the comparison precision ----
# The historical quantile is a binary64 number. A directly unpacked
# pandas scalar is cast back to the binary32 precision of the measured
# field for the comparison. Reproduce it, then compare in binary64 too.
changed <- list()
for (scope in scopes) {
  d <- matching_population(scope)
  for (score in candidate_scores) {
    original <- outer_quarters(d,score,TRUE)
    continuous <- outer_quarters(d,score,FALSE)
    affected <- setdiff(union(original$rows,continuous$rows),intersect(original$rows,continuous$rows))
    if (!length(affected)) next
    changed[[paste(scope,score)]] <- data.table(scope,score,landmark=d$landmark[affected],
          value=d[[score]][affected],lower=original$lower,rounded_lower=float32(original$lower),
          upper=original$upper,rounded_upper=float32(original$upper),
          selected_source=affected %in% original$rows,selected_double=affected %in% continuous$rows)
  }
}
differences <- rbindlist(changed)
print(differences,digits=17)
write_precise(differences,file.path(out,"quartile_changes.tsv"))

# 29e6.2  Compare fitted effects after this single definition changes ----
# This is a numerical sensitivity. The stored historical selection
# remains primary for all later comparisons to the original study.
results <- list()
for (scope in scopes) {
  file <- paste0("forecast_",scope,"_main_ratios.tsv")
  data <- merge(fread(file.path(out,file)),fread(file.path(alternative,file)),
       by=c("score","mode","window"),all=TRUE,suffixes=c("_source","_double"))
  data[,change_ratio:=ratioD_double-ratioD_source]
  data[,change_lower:=ratio_low_double-ratio_low_source]
  data[,change_upper:=ratio_high_double-ratio_high_source]
  data[,sign_change:=sign(ratioD_double)!=sign(ratioD_source)]
  data[,interval_change:=sign(ratio_low_source)!=sign(ratio_low_double) |
                           sign(ratio_high_source)!=sign(ratio_high_double)]
  results[[scope]] <- data
}
profiles <- rbindlist(results,idcol="scope")
print(profiles[change_ratio!=0 | is.na(change_ratio),.(n=.N,max_shift=max(abs(change_ratio)),
        changed_direction=sum(sign_change),changed_interval=sum(interval_change)),by=.(scope,score)])
write_precise(profiles,file.path(out,"quartile_estimates.tsv"))
cat("Saved the membership and estimate changes under",out,"\n")
