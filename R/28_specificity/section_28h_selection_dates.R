# 28_specificity/section_28h_selection_dates.R
# Does reusing held-out dates in the abundance screen alter the
# apparent excess loss? How unusual are Hox-domain responses?
# Unit: one date or a control-defined peak and two-date selection.
# Inputs: 28a–d reference offsets, Hox comparisons, peak and quiet counts.
# Outputs: tables/{corrected,fixed,local}/sensitivity/ aggregate and
# per-peak changes, selection-only abundance and Hox percentiles.
# Working directory: research/R
# Rscript 28_specificity/section_28h_selection_dates.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_specificity/relative_signal.R")
source("28_specificity/heldout_effects.R")
source("28_specificity/measure_tails.R")
root <- peak_result_dir("28_specificity","tables")
versions <- c("corrected","fixed","local")
selected_release <- Sys.getenv("BAP1_QUIET_RELEASE")
if (nzchar(selected_release)) versions <- intersect(versions,strsplit(selected_release,",",fixed=TRUE)[[1L]])
stopifnot(length(versions)>0L)
references <- c("q01","q0","local250","local1000")
restricted_total <- function(table,dates,select) {
  # Keep the equal weighting of the four selected pools. Mutant
  # observations still contribute symmetrically to this coverage screen.
  y <- date_matrices(table,dates)
  m <- sweep(y$mut[,select],2L,dates$N_mut[select],"/")*1e7
  c <- sweep(y$ctrl[,select],2L,dates$N_ctrl[select],"/")*1e7
  (m[,1L]+m[,2L]+c[,1L]+c[,2L])/4
}
for (version in versions) {
  out <- file.path(root,version,"sensitivity")
  dir.create(out,showWarnings=FALSE)
  folder <- file.path(root,version,"null")
  release <- if(version=="fixed") "corrected" else version
  dates <- readRDS(file.path(root,"pools",paste0(release,"_dates.rds")))
  peaks <- readRDS(file.path(folder,"me3_peaks.rds"))
  hox <- fread(file.path(root,release,"hox_by_date.tsv"))[region=="me3_peak_bins"]
  extended <- fread(file.path(root,release,"hoxb_boundaries.tsv"))[
                                         region=="me3_peak_bins" & cluster=="HoxB_expanded"]
  hox <- rbind(hox,extended)
  totals <- comparisons <- records <- ranks <- list()
  for (reference in references) {
    quiet <- reference_table(folder,"me3",reference,"primary")
    available <- !peaks$cre & supported_table(peaks,dates,reference)
    valid <- supported_table(quiet,dates,reference)
    # 28h.1  The pooled set and a typical peak need not agree ----
    # The aggregate gives more influence to peaks with more molecules.
    # Give every eligible peak equal rank for the separate median.
    for (population in c("all","no_active")) {
      keep <- available & peaks$T>=10
      if (population=="no_active") keep <- keep & !peaks$active_overlap
      d <- region_scores(peaks[keep],dates,reference)
      n <- sum(keep)
      totals[[paste(reference,population)]] <- data.table(ref=reference,subset=population,n,date=dates$date,
          aggregate=set_change(d,rep(1,n),rep(TRUE,n),dates),median=apply(d$excess,2L,median))
    }

    # 28h.2  Locate the observed Hox windows in each empirical distribution ----
    # The logged percentile table compares four-date mean excesses.
    # Apply the stated T cutoff separately to each population. Preserve
    # numbers tied with the Hox value to expose any ranking ambiguity.
    if (reference!="q0") {
      for (minimum in c(50,200)) {
        p <- region_scores(peaks[available & peaks$T>=minimum],dates,reference)
        q <- region_scores(quiet[valid & quiet$T>=minimum],dates,reference)
        peak_mean <- rowMeans(p$excess)
        quiet_mean <- rowMeans(q$excess)
        scores <- hox[,.(mean_excess_4dates=mean(get(paste0("excess_",reference)))),by=cluster]
        ranks[[paste(reference,minimum)]] <- scores[,.(ref=reference,tmin=minimum,cluster,
            mean_excess_4dates,
            pct_among_me3_peaks=vapply(mean_excess_4dates,function(x)100*mean(peak_mean<x),numeric(1)),
            n_peaks=length(peak_mean),
            pct_among_quiet_windows=vapply(mean_excess_4dates,function(x)100*mean(quiet_mean<x),numeric(1)),
            n_windows=length(quiet_mean),
            peak_ties=vapply(mean_excess_4dates,function(x)sum(peak_mean==x),integer(1)),
            window_ties=vapply(mean_excess_4dates,function(x)sum(quiet_mean==x),integer(1)))]
      }
    }
    if (!reference %in% c("q01","q0")) next

    # 28h.3  Estimate T and the ten abundance weights without the test dates ----
    # Retain only windows belonging to an eligible source peak. Otherwise
    # a change in the peak denominator would leave the comparison unmatched.
    for (choice in date_pairs) {
      for (definition in c("all_dates(original)","selection_dates_only")) {
        main <- definition=="all_dates(original)"
        abundance <- if (main) peaks$T else restricted_total(peaks,dates,choice)
        keep <- available & !peaks$active_overlap & abundance>=10
        depth <- if (main) quiet$T else restricted_total(quiet,dates,choice)
        take <- keep[quiet$peak+1L] & valid & depth>=10
        adjustment <- match_depth(abundance[keep],depth[take])
        a <- region_scores(peaks[keep],dates,reference)
        b <- region_scores(quiet[take],dates,reference)
        first <- holdout(a,rep(1,sum(keep)),dates,"raw",splits=list(choice))$rows[direction=="loss"]
        second <- holdout(b,adjustment$weights,dates,"raw",splits=list(choice))$rows[direction=="loss"]
        stopifnot(all(first$tail==second$tail),all(first$sel==second$sel))
        label <- paste(reference,date_label(dates,choice),definition)
        records[[label]] <- list(peak=which(keep),quiet=which(take),peak_T=abundance[keep],
                       quiet_T=depth[take],boundaries=adjustment$limits,weights=adjustment$weights)
        comparisons[[label]] <- data.table(ref=reference,T_definition=definition,sel=first$sel,
           tail=first$tail,n_peaks=sum(keep),peaks=first$held_set_excess,quiet=second$held_set_excess)
      }
    }
  }
  measured <- rbindlist(totals)
  values <- rbindlist(comparisons)
  values[,diff:=peaks-quiet]
  summary <- values[,.(n_peaks=mean(n_peaks),peaks=mean(peaks),quiet=mean(quiet),diff=mean(diff),
                       diff_min=min(diff),diff_max=max(diff)),by=.(ref,T_definition,tail)]
  percentile <- rbindlist(ranks)
  print(summary[tail==.05])
  print(percentile[tmin==50 & cluster %in% c("HoxB","HoxB_expanded")])
  write_precise(measured,file.path(out,"aggregate_domains.tsv"))
  write_precise(values,file.path(out,"tfilter_heldout.tsv"))
  write_precise(summary,file.path(out,"tfilter_heldout_summary.tsv"))
  write_precise(percentile,file.path(out,"hox_percentiles.tsv"))
  saveRDS(records,file.path(out,"selection_only_groups.rds"))
  cat("Saved abundance selection and Hox diagnostics in",out,"\n")
}
