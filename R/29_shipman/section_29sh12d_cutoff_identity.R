# 29_shipman/section_29sh12d_cutoff_identity.R
# Was the first discrepant estimate caused by a different high group or by the other mark's quintile?
# Unit    one bin and a six-library IP minus input estimate with two independently varied precision choices
# Inputs  29sh04 double-precision assignments, 29sh12b failed assignments and 29sh10 counts
# Outputs each changed cutoff and bin, plus the four combinations of precision settings
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh12d_cutoff_identity.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_shipman/input_profiles.R")
profiles <- readRDS(file.path(out,"deposited.rds"))
counts <- readRDS(file.path(out,"sampled.rds"))
selectors_used <- fread(file.path(out,"selectors.tsv"))[condition=="QuiKO"]
filters <- c("mq3","mq30","dedup")
history <- file.path(out,"historical")
sets <- earlier <- list()
# 29sh12d.1  Let each precision choice vary independently ----
# The earlier source changed the data type for two operations together.
# Inspect both the threshold on the selector and the stratum of the
# other mark. Count a tie as a group change even at a zero final weight.
for (i in seq_len(nrow(selectors_used))) {
  tag <- selectors_used[i]
  id <- with(tag,choice_id(region,condition,selector,rep))
  file <- paste0(id,".rds")
  old <- readRDS(file.path(history,file))
  current <- readRDS(file.path(out,"matches",file))
  rows <- current$row0+1L
  d <- profiles$grid[rows]
  signal <- cell_profiles(profiles,rows,"QuiKO")[[tag$selector]][,tag$rep]
  changed <- old$high!=current$high | old$low!=current$low | old$other!=current$features$other
  where <- which(changed)
  if (!length(where)) next
  sets[[id]] <- cbind(d[where,.(row0,chrom,start,end)],id=id,signal=signal[where],
         low_before=old$limits[1L],low_after=current$limits[1L],
         high_before=old$limits[2L],high_after=current$limits[2L],
         in_low_before=old$low[where],in_low_after=current$low[where],
         in_high_before=old$high[where],in_high_after=current$high[where],
         quintile_before=old$other[where],quintile_after=current$features$other[where])
  # 29sh12d.2  Refit after changing only one assignment at a time ----
  # Use all three IPs and inputs on the first index. This matches the
  # actual quantity tested in the stopped control.
  for (tail_precision in c("single","double")) for (other_precision in c("single","double")) {
    extremes <- if (tail_precision=="single") old else current
    strata <- copy(current$features)
    if (other_precision=="single") strata[,other:=old$other]
    for (method in adjustments) {
      selected <- extreme_weights(strata,extremes$high,extremes$low,method)
      for (rule in filters) {
        ip <- sampled_counts(counts,rows,"H3K36me3",rule)
        input <- sampled_counts(counts,rows,"input",rule)
        score <- profile_ratios(d$chrom,selected,cbind(input,ip))$log2_ratio
        effect <- mean(score[4:6])-mean(score[1:3])
        earlier[[length(earlier)+1L]] <- data.table(id,tail_precision,other_precision,method,rule,
                      high=sum(selected$high>0),low=sum(selected$low>0),effect)
      }
    }
  }
}
affected <- rbindlist(sets)
ratios <- rbindlist(earlier)
first <- "no_islands_QuiKO_H3K27me3_1"
print(affected[id==first])
print(ratios[id==first & method=="adjusted" & rule=="mq30"])
write_precise(affected,file.path(history,"cutoff_rows.tsv"))
write_precise(ratios,file.path(history,"cutoff_sensitivity.tsv"))
cat("Saved every changed assignment and its two-factor check in",history,"\n")
