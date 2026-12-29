# 24_scale/section_24j_heldout_density.R
# At comparable baseline density, do H3K27me3 regions change more than
# quiet windows measured in independent libraries?
# Unit: a region assigned by two control dates, evaluated on the other two.
# Inputs: 24d region and peak annotations, 24e1 identities and 24g matrices.
# Outputs: tables/heldout/ assignments, selection and evaluation dates,
# decile estimates, support, date-level effects and peak-filter sensitivities.
# Working directory: research/R
# Rscript 24_scale/section_24j_heldout_density.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("24_scale/density_groups.R")
out <- file.path(peak_result_dir("24_scale","tables"),"heldout")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
libraries <- fread("24_scale/tables/trace/version_hashes.tsv",colClasses=list(character="date"))
annotations <- readRDS(file.path(peak_result_dir("24_scale","tables"),"trace/eligibility.rds"))
matrices <- readRDS("24_scale/tables/regions/matrices.rds")
dates <- sort(unique(libraries$date))
splits <- combn(dates,2,simplify=FALSE)
minimum <- 100L
scales <- c(share="share_q30u",midpoint="midpoint_readable",fragcount="depth_q30u")

# 24j.1  Examine one split with no overlap of density and evaluation dates ----
# Select using mean signal in controls. Test on BOTH genotypes on the
# other dates. Pool peak and tile densities into one ordered distribution.
# Peak rows precede tile rows, determining the rank of an exact tie.
paired_sets <- function(sc) {
  peak <- region_profile("me3late",sc,matrices,annotations,libraries)
  tile <- region_profile("quietwin",sc,matrices,annotations,libraries)
  rbindlist(list(me3=peak,quiet=tile),idcol="group")
}
selection <- splits[[1L]]
evaluation <- setdiff(dates,selection)
selected_ctrl <- libraries[date %in% selection & genotype=="ctrl",lib]
p <- paired_sets("share_q30u")
p[,first_density:=rowMeans(as.matrix(.SD))/nb,.SDcols=selected_ctrl]
p[first_density>0,decile:=density_decile(first_density,rank_first=TRUE)]
cell <- p[decile==5 & group=="me3"]
print(cell[1:3,.(chrom,start,end,nb,first_density,decile)])
cat("Dates used only for assigning density",selection,"\n")
print(date_ratios(cell,evaluation,libraries))
cat("Date-averaged effect",mean(date_ratios(cell,evaluation,libraries)),"\n")

# 24j.2  Define the filtering alternatives by their source libraries ----
# The strict exclusion reuses peaks from outcome libraries. A stricter
# test of independence selects mutant peaks only from the first two dates.
# The original control consensus is still shared. Section 24k quantifies
# the effect of replacing that consensus with single-library peak sets.
direction_groups <- function(d,selection) {
  variables <- paste0("mut_",format(as.Date(selection),"%y%m%d"))
  near_selection <- rowSums(as.matrix(d[,..variables]))>0L
  list(all=rep(TRUE,nrow(d)),strict5=d$strict5,
       strict_ctrlonly=!d$ctrl_extra,other_only=!d$near_other,
       heldout_mutpeaks=!d$near_other & !near_selection,
       near_selection_date_mut_peaks=!d$near_other & near_selection,
       removed_by_outcome_sets=!d$strict5 & !d$ctrl_extra,
       touch_ub_outcome=d$ub_outcome,only_ub=d$ub_outcome & !d$near_other,
       other_only_removed=!d$ub_outcome & d$near_other)
}
# Retain one row per candidate, including exclusions and no-signal loci.
# -1 means excluded by the named filter, 0 means no usable density.
compare_sets <- function(d,include,unit) {
  density <- if(unit=="per_bin") d$level/d$nb else d$level/d$nonN
  positive <- include & is.finite(density) & density>0
  assigned <- rep(-1L,nrow(d))
  assigned[include] <- 0L
  assigned[positive] <- density_decile(density[positive],rank_first=TRUE)
  cells <- d[positive,.(group,level,nb,nonN,c1,m1,c2,m2)]
  cells[,decile:=assigned[positive]]
  cells[,height:=density[positive]]
  # A mean over two log ratios gives the dates equal weights even when
  # one date has twice as many libraries. Store both to inspect the sign.
  values <- cells[,.(n=.N,mean_log2dens=mean(log2(height)),readable_frac=mean(nonN/nb),
                     log2dens_nonN=mean(log2(level/(50*nonN))),
                     date1=ratio_of_sums(c1,m1),date2=ratio_of_sums(c2,m2)),by=.(decile,group)]
  values[,ros:=(date1+date2)/2]
  wide <- dcast(values,decile~group,value.var=c("n","mean_log2dens","readable_frac","ros",
                                                 "log2dens_nonN","date1","date2"))
  wide[,diff:=ros_me3-ros_quiet]
  wide[,dens_gap_me3_minus_quiet:=log2dens_nonN_me3-log2dens_nonN_quiet]
  list(values=wide,assigned=assigned)
}

# 24j.3  Use all six date pairs. Vary density unit and denominator separately ----
# A readable equivalent of one bin equals 50 non-N bases. The per-bin
# calculation includes masked bases in the denominator. Early work also
# divided signal by fragment count. Its estimates are labeled fragcount.
split_results <- membership <- unmatched <- list()
filters <- c("all","strict5","strict_ctrlonly","other_only","heldout_mutpeaks","noUbPeak")
for (sc in names(scales)) {
  d <- paired_sets(scales[sc])
  for (sel in splits) {
    ev <- setdiff(dates,sel)
    selection_key <- paste(sel,collapse="+")
    stopifnot(length(ev)==2L,!any(ev %in% sel))
    training <- libraries[date %in% sel & genotype=="ctrl",lib]
    d[,level:=rowMeans(as.matrix(.SD)),.SDcols=training]
    first <- date_signals(d,ev[1L],libraries)
    second <- date_signals(d,ev[2L],libraries)
    d[,c("c1","m1","c2","m2"):=list(first$ctrl,first$mut,second$ctrl,second$mut)]
    masks <- direction_groups(d,sel)
    # Effects in removed tiles, without first matching on density.
    for (mask in names(masks)) {
      tile <- d[masks[[mask]] & group=="quiet"]
      a <- date_ratios(tile,ev,libraries)
      unmatched[[paste(sc,selection_key,mask)]] <- data.table(scale=sc,selection_dates=selection_key,
         group=mask,n=nrow(tile),ros=mean(a),date1=ev[1],date2=ev[2],ros1=a[1],ros2=a[2])
    }
    for (candidate in filters) {
      omit_ub <- candidate=="noUbPeak"
      quiet <- if (omit_ub) "strict5" else candidate
      peak_label <- if (omit_ub) "me3_noUbPeak" else "me3_all"
      include <- (d$group=="me3" & (!omit_ub | !d$tested)) |
                 (d$group=="quiet" & masks[[quiet]])
      contrast <- paste(peak_label,"vs",paste0("quiet_",quiet))
      for (unit in c("per_bin","per_readable_bp")) {
        answer <- compare_sets(d,include,unit)
        id <- paste(sc,selection_key,candidate,unit)
        membership[[id]] <- answer$assigned
        split_results[[id]] <- cbind(scale=sc,density=unit,selection_dates=selection_key,
          comparison=contrast,evaluation1=ev[1],evaluation2=ev[2],answer$values)
      }
    }
    cat(sc,"trained on",selection_key,"tested on",ev,"\n")
  }
}
results <- rbindlist(split_results)
without_matching <- rbindlist(unmatched)
saveRDS(list(key=d[,.(group,set,index,chrom,start,end)],assignments=membership),
        file.path(out,"decile_assignments.rds"))
write_precise(results,file.path(out,"split_effects.tsv"))
write_precise(without_matching,file.path(out,"tile_exclusions.tsv"))

# 24j.4  Restrict the summary to deciles with support in both sets ----
# The six splits reuse libraries. Minima and maxima here describe split
# sensitivity. They are not independent replicates for a confidence limit.
supported <- results[n_me3>=minimum & n_quiet>=minimum]
summary <- supported[,.(n_splits=.N,n_me3=mean(n_me3),n_quiet=mean(n_quiet),
  ros_me3=mean(ros_me3),ros_quiet=mean(ros_quiet),diff_min=min(diff),diff_max=max(diff),
  diff=mean(diff),log2dens_me3_minus_quiet=mean(mean_log2dens_me3-mean_log2dens_quiet),
  dens_gap=mean(dens_gap_me3_minus_quiet),rfrac_me3=mean(readable_frac_me3),
  rfrac_q=mean(readable_frac_quiet)),by=.(scale,density,comparison,decile)]
print(summary[scale=="share" & density=="per_bin" & comparison=="me3_all vs quiet_strict5",
              .(decile,n_splits,ros_me3,ros_quiet,diff,diff_min,diff_max)])
tile_mean <- without_matching[,.(mean_n=mean(n),mean_effect=mean(ros),minimum=min(ros),
                               maximum=max(ros)),by=.(scale,group)]
print(tile_mean[scale=="midpoint"])
write_precise(summary,file.path(out,"summary.tsv"))
write_precise(tile_mean,file.path(out,"tile_exclusion_means.tsv"))

# Compute the unpaired-by-selection reference once per actual date.
# No mutant peak filter depending on the held-out date enters this table.
mid <- paired_sets("midpoint_readable")[group=="quiet"]
groups <- direction_groups(mid,splits[[1L]])
fixed <- c("all","strict5","touch_ub_outcome","other_only_removed","other_only")
by_date <- rbindlist(lapply(fixed,function(k) {
  tile <- mid[groups[[k]]]
  x <- date_ratios(tile,dates,libraries)
  as.data.table(c(list(group=k,n_windows=nrow(tile)),as.list(x),list(mean_dates=mean(x))))
}))
write_precise(by_date,file.path(out,"midpoint_groups.tsv"))
cat("Saved held-out effects, selection masks and support in",out,"\n")
