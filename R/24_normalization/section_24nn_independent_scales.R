# 24_normalization/section_24nn_independent_scales.R
# Which retrospective estimates persist with the alternate count rules?
# Unit is a library or independent collection. Inputs are the sorted
# recount from 24nd/i, 24nh exact IgG and the archived-sample calibration in 27i.
# Outputs in tables/independent include adult_offsets.tsv, per-library
# backgrounds, ESC recalibration, duplicate differences and sign tallies.
# Working directory is research/R
# Rscript 24_normalization/section_24nn_independent_scales.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/independent_scales.R")
root <- peak_result_dir("24_normalization","tables")
out <- file.path(root,"independent")
samples <- fread(file.path(out,"all_counts.tsv"),colClasses=list(character="unit"))
coverage <- readRDS(file.path(root,"igg_regions.rds"))$kb100
conway <- fread("27_esc/tables/calibration/conway_ev_scales.tsv")
offsets <- fread(file.path(root,"genotype_offsets_summary.tsv"))

# 24nn.1  Recompute unadjusted class effects from readable midpoints ----
# Each collection date receives one vote, irrespective of library count.
ub <- samples[system=="adult" & mark=="H2AK119ub"]
classes <- c(setNames(class_names[1:7],class_names[1:7]),DB_up="ov_up",DB_down="ov_down",hox="hox")
depth <- rbindlist(lapply(names(classes),function(group) {
  raw <- ub[[classes[[group]]]]
  effect <- by_unit(ub,log2(raw/ub$N))
  dates <- setNames(as.list(effect),paste0("d",names(effect)))
  cbind(data.table(mark="H2AK119ub",cls=group,mean=mean(effect)),as.data.table(dates))
}))
print(depth[,.(cls,mean)])
write_precise(depth,file.path(out,"adult_ub_depth_effects.tsv"))

# 24nn.2  Re-assess the sign with and without the background family ----
observed <- offsets[system=="adult" & mark=="H2AK119ub"]
families <- list("all 22 variants"=observed,
                 "without M8 background bounds (13)"=observed[!startsWith(method,"M8")])
tallies <- rbindlist(lapply(names(families),function(family) {
  levels <- families[[family]]$mean
  result <- list(set=family,n=length(levels),S_min=min(levels),S_max=max(levels))
  for (group in c("active","DB_up","ub_other","flank","quiet_inter","quiet_genic","me3_only","DB_down","hox")) {
    change <- depth[cls==group,mean]+levels
    result[[paste0(group,"_min")]] <- min(change)
    result[[paste0(group,"_max")]] <- max(change)
    result[[paste0(group,"_n_neg")]] <- sum(change<0)
  }
  as.data.table(result)
}))
write_precise(tallies,file.path(out,"n2_tallies.tsv"))

# 24nn.3  Integrate 100 kb backgrounds under the independent rule ----
# Here the last partial window uses a full 100 kb denominator. Eligibility
# is computed directly from 50 bp bins. Hold the count definition fixed.
assays <- unique(samples[mark!="input",.(system,mark)])
adult <- control <- esc <- list()
for (i in seq_len(nrow(assays))) {
  tissue <- assays$system[i]
  assay <- assays$mark[i]
  lib <- samples[system==tissue & mark==assay]
  grid <- readRDS(bin_file(root,tissue))
  kb10 <- recount_matrix(root,lib,"kb10")
  kb100 <- recount_matrix(root,lib,"kb100")
  sf <- ratio_scale(kb10[grid$kb10$rf_direct>=.5,,drop=FALSE])
  factors <- list(M5_median_ratio=log2(lib$N/sf$factors),
                  M6a_far_unmarked=-log2(lib$far/lib$N))
  shapes <- direct_background(kb100,grid,if(tissue=="adult") coverage else NULL)
  factors <- c(factors,shapes)
  if (tissue=="adult") {
    control[[assay]] <- cbind(lib[,.(system,mark,run,name,unit,genotype,N)],
                data.table(a_M8_IgG1_q0.01=factors$M8_IgG1_q0.01,a_M6a=factors$M6a_far_unmarked))
    adult[[assay]] <- rbindlist(lapply(names(factors),function(method) {
      d <- by_unit(lib,factors[[method]])
      cbind(data.table(system=tissue,mark=assay,method=method,mean=mean(d),sd_dates=sd(d)),
            as.data.table(setNames(as.list(d),paste0("d",names(d)))))
    }))
  } else {
    # 24nn.4  Do two fly calibration definitions give the same conclusion? ----
    # Preserve both the supplied table factor and the raw input adjustment.
    benchmark <- c(calibrated(lib,conway),factors)
    esc[[assay]] <- rbindlist(lapply(names(benchmark),function(method) {
      delta <- by_unit(lib,benchmark[[method]])
      data.table(mark=assay,method=method,pair1=delta["pair1"],pair2=delta["pair2"])
    }))
  }
}
independent <- rbindlist(adult,fill=TRUE)
levels <- rbindlist(control)
benchmark <- rbindlist(esc)
print(benchmark[startsWith(method,"truth")])
write_precise(independent,file.path(out,"adult_offsets.tsv"))
write_precise(benchmark,file.path(out,"esc_recomputed.tsv"))
write_precise(levels,file.path(out,"per_library_background_scales.tsv"))

# 24nn.5  Distinguish genotype shifts from within-date replicate variation ----
differences <- levels[,if (.N==2L) list(libs=paste(name,collapse=";"),
     diff_M8=diff(a_M8_IgG1_q0.01),diff_M6a=diff(a_M6a)),by=.(mark,unit,genotype)]
print(differences[order(-abs(diff_M8))])
write_precise(differences,file.path(out,"duplicate_background_diffs.tsv"))
cat("Saved independent scaling checks in",out,"\n")

