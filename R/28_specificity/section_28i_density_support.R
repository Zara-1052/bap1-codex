# 28_specificity/section_28i_density_support.R
# At the same control density, is a quiet window a suitable comparison?
# Unit: one domain or quiet window, assigned to a density decile from
# two control dates and evaluated on the other dates.
# Inputs: 28d reference windows and peaks with nominal and measured
# non-N width, adult full-width tested ub intervals and 28a totals.
# Outputs: tables/*/density/ selection support, outcome overlap, width
# corrections, held-out changes and summarized decile estimates.
# Working directory: research/R
# Rscript 28_specificity/section_28i_density_support.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/window_features.R")
source("28_specificity/relative_signal.R")
source("28_specificity/heldout_effects.R")
source("28_specificity/measure_tails.R")
source("28_specificity/quiet_bands.R")
root <- peak_result_dir("28_specificity","tables")
versions <- c("corrected","fixed","local")
selected_release <- Sys.getenv("BAP1_QUIET_RELEASE")
if(nzchar(selected_release)) versions <- intersect(versions,strsplit(selected_release,",",fixed=TRUE)[[1L]])
stopifnot(length(versions)>0L)
widths <- c(original_nominal_bp="readable_bp",corrected_true_bp="true_bp")
for (version in versions) {
  folder <- file.path(root,version,"null")
  out <- file.path(root,version,"density")
  dir.create(out,showWarnings=FALSE)
  release <- if (version=="fixed") "corrected" else version
  dates <- readRDS(file.path(root,"pools",paste0(release,"_dates.rds")))
  primary <- readRDS(file.path(folder,"me3_peaks.rds"))
  tested <- readRDS(file.path(folder,"ub_peaks.rds"))[,.(chrom,start,end)]
  tags <- overlap <- widths_check <- changes <- memberships <- list()

  # 28i.1  Remove any quiet span touching a tested ub peak ----
  # The overlap filter includes invariant peaks. The window itself is
  # quiet under the control labels. That does not exclude testing when
  # both mutant and control data were used to select peak candidates.
  for (reference in c("q01","local250")) {
    eligible <- primary$T>=10 & !primary$cre & supported_table(primary,dates,reference)
    peaks <- primary[eligible]
    sets <- list(peaks=peaks)
    for (kind in c("primary","samewidth")) {
      sample <- reference_table(folder,"me3",reference,kind)
      keep <- eligible[sample$peak+1L] & sample$T>=10 & supported_table(sample,dates,reference)
      current <- sample[keep]
      touch <- interval_counts(current,tested)>0L
      current[,touch_ub:=touch]
      sets[[paste0(kind,"_all")]] <- current
      sets[[paste0(kind,"_no_ub_peak")]] <- current[!touch]
      tags[[paste(reference,kind)]] <- cbind(ref=reference,null=kind,
           current[,.(peak,draw,chrom,start,end,quiet_bins,readable_bp,true_bp,touch_ub)])
      if (kind=="primary") {
        ratio <- current$true_bp/current$readable_bp
        widths_check[[reference]] <- data.table(ref=reference,n_windows=nrow(current),
                  mean_true_over_nominal=mean(ratio),median=median(ratio),p05=quantile(ratio,.05))
      }
    }

    # 28i.2  Compare density denominators without changing any molecule ----
    # A peak's width is the sum of non-N fractions over qualifying bins.
    # Calling every quiet bin 50 bp understates its density in proportion
    # to its missing sequence. Correct that denominator separately.
    for (method in names(widths)) {
      result <- density_comparison(sets,dates,reference,name=widths[[method]])
      key <- paste(reference,method)
      memberships[[key]] <- result$assignments
      fields <- cbind(universe="me3",subset="me3_all",tmin=10L,ref=reference,
                      result$rows,readable_bp_version=method)
      changes[[key]] <- fields
      for (kind in c("primary","samewidth")) for (select in date_pairs) {
        label <- paste0(kind,"_all")
        split <- date_label(dates,select)
        assigned <- as.integer(result$assignments[[paste(split,label)]])
        flags <- sets[[label]]$touch_ub
        stopifnot(length(assigned)==length(flags))
        overlap[[paste(key,kind,split)]] <- data.table(ref=reference,null=kind,sel=split,decile=0:9,
          n=tabulate(assigned,nbins=10L),n_touch_ub=tabulate(assigned[flags],nbins=10L),
          readable_bp_version=method)
      }
    }
  }
  rates <- rbindlist(overlap)
  touching <- rates[,.(n=mean(n),n_touch_ub=mean(n_touch_ub),
        frac_touch_ub=if(sum(n)>0L)sum(n_touch_ub)/sum(n) else NA_real_),
           by=.(ref,null,decile,readable_bp_version)]
  effects <- rbindlist(changes,use.names=TRUE)
  estimates <- effects[is.finite(held_set_excess),.(n=mean(n),held=mean(held_set_excess),
      held_min=min(held_set_excess),held_max=max(held_set_excess),supported_splits=.N),
      by=.(ref,set,decile,readable_bp_version)]
  # Preserve cases that fail the twenty-window criterion in either
  # method. Differences in n are changes of membership, not count loss.
  compare <- dcast(effects,ref+set+decile+sel~readable_bp_version,value.var=c("n","held_set_excess"))
  compare[,changed_support:=xor(n_original_nominal_bp>=20L,n_corrected_true_bp>=20L)]
  compare[,delta:=held_set_excess_corrected_true_bp-held_set_excess_original_nominal_bp]
  print(rbindlist(widths_check))
  print(estimates[set=="primary_no_ub_peak" & ref=="q01" & decile %in% 1:3])
  print(compare[,.(changed_n=sum(n_original_nominal_bp!=n_corrected_true_bp),
               changed_support=sum(changed_support)),by=set])
  write_precise(effects,file.path(out,"density_strata.tsv"))
  write_precise(estimates,file.path(out,"summary.tsv"))
  write_precise(rbindlist(tags),file.path(out,"window_overlaps.tsv.gz"))
  write_precise(rbindlist(widths_check),file.path(out,"readable_fraction.tsv"))
  write_precise(rates,file.path(out,"touch_by_split.tsv"))
  write_precise(touching,file.path(out,"touch_summary.tsv"))
  write_precise(compare,file.path(out,"width_effects.tsv"))
  saveRDS(memberships,file.path(out,"density_groups.rds"))
  cat("Saved density support and alternate widths in",out,"\n")
}
