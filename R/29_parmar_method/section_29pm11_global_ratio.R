# 29_parmar_method/section_29pm11_global_ratio.R
# How much unmeasured total H2AK119ub would reverse the apparent majority?
# Unit    one assumed log2 mutant total ratio, refitting the same adult regions
# Inputs  29pm10 equal-total matrices and adult sample design
# Outputs all 42 model fits and crossover ranges for counts and median effects
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm11_global_ratio.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
source("29_parmar_method/adult_comparisons.R")
dest <- file.path(out,"fits")
design <- readRDS(file.path(dest,"adult_design.rds"))
mutant <- design[,"mut"]==1
ratios <- seq(-.40,.60,by=.05)

# 29pm11.1  Move the whole mutant group together ----
# A 0.15 log2 shift represents 2^0.15 times the signal per nucleus
# assumed by equal totals. The observed data do not estimate that
# factor. Apply it before the moderated test and the BH correction.
change_total <- function(x,log_ratio) {
  x[,mutant] <- x[,mutant]*2^log_ratio
  x
}
peaks <- readRDS(file.path(dest,"me3late.rds"))$inputs[["depth (equal track total)"]]
print(rbind(equal_total=peaks[1,],higher_total=change_total(peaks,.15)[1,]))

# 29pm11.2  Refit each region family across the same exploratory grid ----
# Hold the BED fixed. Retain every region-level adjusted probability
# so a changed call can be traced to the assumed magnitude.
counts <- list()
for (panel in c("me3late","pcgenes")) {
  x <- readRDS(file.path(dest,paste0(panel,".rds")))$inputs[["depth (equal track total)"]]
  fits <- list()
  for (value in ratios) {
    label <- sprintf("depth x 2^%.2f on mutants",value)
    adjusted <- change_total(x,value)
    fitted <- adult_effect(adjusted,design)
    row <- call_summary(fitted,adjusted,panel,label)
    row[,c_log2_mut_total_vs_depth:=value]
    counts[[paste(panel,label)]] <- row
    fits[[label]] <- fitted
  }
  saveRDS(fits,file.path(dest,paste0(panel,"_sweep.rds")))
}
grid <- rbindlist(counts)
print(grid[,.(regions,c_log2_mut_total_vs_depth,down_adjP05,up_adjP05,median_FC_ratio_of_means)])
write_precise(grid,file.path(dest,"global_ratio_sweep.tsv"))

# 29pm11.3  Report intervals between grid points without interpolation ----
# Call balance and median regional change can reverse at different ratios.
crossings <- grid[,.(last_more_down=max(c_log2_mut_total_vs_depth[down_adjP05>up_adjP05]),
      first_more_up=min(c_log2_mut_total_vs_depth[down_adjP05<up_adjP05]),
      last_negative=max(c_log2_mut_total_vs_depth[median_FC_ratio_of_means<0]),
      first_positive=min(c_log2_mut_total_vs_depth[median_FC_ratio_of_means>0])),by=regions]
print(crossings)
print(crossings[,lapply(.SD,function(x)2^x),by=regions])
write_precise(crossings,file.path(dest,"crossings.tsv"))
cat("Saved region-level fits, grid and crossover intervals in",dest,"\n")
