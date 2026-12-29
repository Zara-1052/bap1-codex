# 23_peak_coordinates/section_23co07b_stable_windows.R
# Can a shifted 20 kb neighborhood change which 10 kb control-stable windows set the scale?
# Unit    one 10 kb window in one selection split and one held-out library
# Inputs  24na peak coordinates, 24nc counts and 24nj and 24nv adult M9a selections
# Outputs both endpoint decisions, stable membership and held-out scale changes
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co07b_stable_windows.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "24_normalization"
original <- file.path(study,"tables")
revised <- file.path(out,study)
source("24_normalization/anchors_for_scaling.R")
panels <- readRDS(file.path(revised,"peaks.rds"))
grid <- readRDS(file.path(revised,"matrices/adult_bins.rds"))$kb10
labels <- sub("[.]rds$","",list.files(file.path(revised,"anchors"),pattern="^adult_"))
np <- reticulate::import("numpy",convert=FALSE)

# 23co07b.1  Separate the shifted start from the inclusive right bin ----
# M9a excludes a 20 kb neighborhood of differential peaks, after selecting
# high and stable 10 kb control signals. The earlier upper index included
# the bin at end+20 kb even when the two intervals only touched. Compare
# that rule to strict overlap against the restored interval.
nearby_peaks <- function(peaks) {
  near <- logical(nrow(grid))
  for (chr in unique(grid$chrom)) {
    i <- which(grid$chrom==chr)
    p <- peaks[chrom==chr & label!="invariant"]
    first <- sort(pmax(0L,p$start-20000L))
    final <- sort(p$end+20000L)
    near[i] <- findInterval(grid$start[i]+9999L,first)>findInterval(grid$start[i],final)
  }
  near
}
paths <- function(base,panel,mode) if (mode=="exact")
  file.path(base,"exact",paste0(panel,"_anchors.rds")) else
  file.path(base,"anchors",paste0(panel,".rds"))
example <- readRDS(paths(revised,"adult_H2AK119ub","exact"))$splits$M9a
literal <- nearby_peaks(panels$adult_H2AK119ub)
print(grid[which(literal!=example$near)])

# 23co07b.2  Revisit only the windows at a changed boundary ----
# The percentile and variability cutpoints are computed before the
# exclusion. Reconstruct the control SD at the affected positions using
# the same log transformation, then compare with the stored cutpoint.
flags <- results <- list()
for (tag in labels) {
  panel <- sub("_ds1p45M.*","",tag)
  strict <- nearby_peaks(panels[[panel]])
  counts <- readRDS(file.path(revised,"matrices",paste0(tag,".rds")))
  x <- counts$kb10
  depth <- colSums(x)
  lib <- counts$libraries
  for (mode in c("historical","exact")) {
    old <- readRDS(paths(original,tag,mode))$splits$M9a
    cur <- readRDS(paths(revised,tag,mode))$splits$M9a
    stopifnot(identical(colnames(x),lib$name))
    affected <- which(old$near!=cur$near | cur$near!=strict)
    adjusted <- cur$estimates
    for (k in seq_along(cur$choices)) {
      comparison <- old$choices[[k]]
      choice <- cur$choices[[k]]
      stopifnot(identical(comparison$training,choice$training),identical(comparison$evaluated,choice$evaluated))
      updated <- choice$design$use
      if (length(affected)) {
        use <- which(lib$genotype=="ctrl" & lib$unit %in% choice$fit)
        rpm <- sweep(x[affected,use,drop=FALSE],2L,depth[use],"/")*1e6
        levels <- reticulate::py_to_r(np$log2(rpm+.5))
        centered <- (levels-ordered_average(levels))^2
        spread <- sqrt(Reduce(`+`,lapply(seq_along(use),function(j)centered[,j]))/(length(use)-1))
        selected <- choice$design$high[affected] & spread<=choice$design$limit
        stopifnot(all(choice$design$use[affected]==(selected & !cur$near[affected])))
        updated[affected] <- selected & !strict[affected]
        flags[[paste(tag,mode,k)]] <- cbind(grid[affected,.(chrom,start)],panel=tag,mode=mode,
           split=k,stable=selected,old_near=old$near[affected],new_near=cur$near[affected],
           literal_near=strict[affected],old_used=comparison$design$use[affected],
           new_used=choice$design$use[affected],literal_used=updated[affected])
      }
      held <- lib$unit %in% choice$evaluated
      altered <- -log2(colSums(x[updated,held,drop=FALSE])/depth[held])
      adjusted[held,k] <- altered
    }
    results[[paste(tag,mode)]] <- data.table(panel=tag,mode=mode,name=lib$name,unit=lib$unit,
        genotype=lib$genotype,as_read=old$scale,workbook=cur$scale,literal=rowMeans(adjusted,na.rm=TRUE))
  }
}
decisions <- rbindlist(flags)
scales <- rbindlist(results)
print(decisions[old_used!=new_used | new_used!=literal_used])
print(scales[,.(start_changes=sum(as_read!=workbook),right_changes=sum(workbook!=literal)),by=.(panel,mode)])
write_precise(decisions,file.path(summary_dir,"normalization_M9_windows.tsv"))
write_precise(scales,file.path(summary_dir,"normalization_M9_scales.tsv"))
cat("Saved selection decisions and held-out scales in",summary_dir,"\n")
