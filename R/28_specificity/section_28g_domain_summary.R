# 28_specificity/section_28g_domain_summary.R
# How much additional loss is measured beyond the spread observed in
# quiet windows? How much of the library supports a replicated change?
# Unit: one comparison and one of six overlapping two-date splits.
# Inputs: 28e held-out tails, calls, covariance, density, and 28f
# frequency-matched DiffBind subsets.
# Outputs: tables/*/summary/ estimates and per-split contrasts.
# Working directory: research/R
# Rscript 28_specificity/section_28g_domain_summary.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
root <- peak_result_dir("28_specificity","tables")
versions <- c("corrected","fixed","local","global","float32","width_only")
selected <- Sys.getenv("BAP1_QUIET_RELEASE")
if (nzchar(selected)) versions <- intersect(versions,strsplit(selected,",",fixed=TRUE)[[1L]])
stopifnot(length(versions)>0L)
identity <- c("universe","subset","tmin","cre","ref","rank","tail","direction")
split_id <- c(identity,"sel","held")

for (version in versions) {
  folder <- file.path(root,version,"effects")
  out <- file.path(root,version,"summary")
  dir.create(out,showWarnings=FALSE)
  early <- version %in% c("global","float32","width_only")
  tails <- fread(file.path(folder,"heldout_tails.tsv.gz"),na.strings="NA")
  calls <- fread(file.path(folder,"band_calls.tsv.gz"),na.strings="NA")
  covariance <- fread(file.path(folder,"crosspair_cov.tsv.gz"),na.strings="NA")
  if (early) {
    # Separate earlier analyses also report individual random draws.
    # Compare the pooled estimates here and leave the extra rows in 28e.
    tails <- tails[draw %in% c("-","pooled")]
    setnames(tails,"held_median_peak_excess","held_median_excess")
    calls <- calls[draw=="pooled"]
    setnames(calls,"null_frac_windows","null_frac")
    calls[,c("band","n_peaks_unclassifiable"):=list("primary",NA_integer_)]
    covariance <- covariance[draw %in% c("-","pooled")]
  }

  # 28g.1  Compare tails selected and evaluated on the same date pair ----
  # The peak tail and its quiet comparator select their own members.
  # Interpret the mass difference relative to the held-out share of
  # control fragments in the selected peak subset.
  observed <- tails[null=="peaks"]
  alternatives <- list(quiet=tails[null=="primary" & weighting=="Tmatched"],
                       binom=tails[null=="binomial"],samewidth=tails[null=="samewidth"])
  paired <- copy(observed)
  for (name in names(alternatives)) {
    x <- alternatives[[name]]
    keep <- c("insample_set_excess","held_set_excess","held_excess_date1","held_excess_date2")
    x <- x[,c(split_id,keep),with=FALSE]
    stopifnot(!anyDuplicated(x,by=split_id))
    setnames(x,keep,paste0(name,c("_insample","_held","_date1","_date2")))
    paired <- merge(paired,x,by=split_id,all.x=TRUE)
  }
  paired[,diff_q:=held_set_excess-quiet_held]
  paired[,diff_q_d1:=held_excess_date1-quiet_date1]
  paired[,diff_q_d2:=held_excess_date2-quiet_date2]
  paired[,sign:=fifelse(direction=="loss",-1,1)]
  paired[,mass_vs_quiet:=ctrl_frag_share_held*sign*(2^diff_q-1)]
  paired[,mass_vs_binom:=ctrl_frag_share_held*sign*(2^(held_set_excess-binom_held)-1)]
  paired[,n_beyond:=as.integer(sign*diff_q_d1>0)+as.integer(sign*diff_q_d2>0)]
  stopifnot(all(paired[, .N,by=identity]$N==6L))
  summary <- paired[,.(n_selected=mean(n_selected),ctrl_share=mean(ctrl_frag_share_held),
      insample=mean(insample_set_excess),held=mean(held_set_excess),
      held_min=min(held_set_excess),held_max=max(held_set_excess),held_median=mean(held_median_excess),
      quiet_insample=mean(quiet_insample),quiet_held=mean(quiet_held),
      binom_insample=mean(binom_insample),binom_held=mean(binom_held),
      samewidth_insample=mean(samewidth_insample),samewidth_held=mean(samewidth_held),
      diff_vs_quiet=mean(diff_q),diff_vs_quiet_min=min(diff_q),diff_vs_quiet_max=max(diff_q),
      held_dates_beyond_quiet_of_12=sum(n_beyond),mass_vs_quiet=mean(mass_vs_quiet),
      mass_vs_binom=mean(mass_vs_binom)),by=identity]
  print(summary[subset=="me3_no_active" & tmin==10 & cre=="cre_excluded" & ref=="q01" &
         rank=="raw" & direction=="loss",.(tail,n_selected,held,quiet_held,diff_vs_quiet,mass_vs_quiet)])
  write_precise(paired,file.path(out,"per_split.tsv.gz"))
  write_precise(summary,file.path(out,"tails_summary.tsv"))

  # 28g.2  A replicated tail must cross its own matched threshold twice ----
  # A call is descriptive. The same six overlapping splits are used in
  # the expected fraction, so their spread is a sensitivity measure.
  repeated <- calls[,.(n_peaks=mean(n_peaks),unclassifiable=mean(n_peaks_unclassifiable),
            n_called=mean(n_called),frac_peaks=mean(frac_peaks),null_frac=mean(null_frac),
            net_frac_peaks=mean(net_frac_peaks),net_frac_min=min(net_frac_peaks),net_frac_max=max(net_frac_peaks),
            ctrl_frag_frac=mean(ctrl_frag_frac),null_ctrl_frag_frac=mean(null_ctrl_frag_frac),
            net_ctrl_frag_frac=mean(net_ctrl_frag_frac),net_ctrl_min=min(net_ctrl_frag_frac),
            net_ctrl_max=max(net_ctrl_frag_frac),held_excess_called=mean(held_set_excess_called,na.rm=TRUE)),
            by=.(universe,subset,tmin,cre,band,ref,direction)]
  stability <- covariance[,.(cov=mean(cov),cov_min=min(cov),cov_max=max(cov),
                         corr=mean(corr),var_A=mean(var_A)),by=.(universe,subset,tmin,cre,ref,null,weighting)]
  stability[,sd_reproducible:=sqrt(pmax(cov,0))]
  write_precise(repeated,file.path(out,"band_summary.tsv"))
  write_precise(stability,file.path(out,"crosspair_summary.tsv"))
  if (!early) {
    density <- fread(file.path(folder,"density_strata.tsv.gz"),na.strings="NA")
    supported <- density[is.finite(held_set_excess),.(n=mean(n),held=mean(held_set_excess),
            held_min=min(held_set_excess),held_max=max(held_set_excess),insample=mean(insample_set_excess),
            ctrl_share=mean(ctrl_frag_share_held,na.rm=TRUE),dens_lo=mean(dens_lo)),
            by=.(universe,subset,ref,set,decile)]
    write_precise(supported,file.path(out,"density_summary.tsv"))
  }

  # 28g.3  Compare the apparent DiffBind result with newly selected tails ----
  # Preserve incomplete validation fields as missing for the simulated
  # and random populations, which have no original DiffBind membership.
  if (!early) {
    independent <- fread(file.path(folder,"diffbind_heldout_sized.tsv"),na.strings="NA")
    grouped <- independent[,.(n_selected=mean(n_selected),insample=mean(insample_set_excess),
            held=mean(held_set_excess),held_min=min(held_set_excess),held_max=max(held_set_excess),
            ctrl_share=mean(ctrl_frag_share_held),precision=mean(precision_vs_set),recall=mean(recall_of_set)),
            by=.(tmin,ref,rank,direction,null)]
    original <- fread(file.path(folder,"diffbind_insample_excess.tsv"),colClasses=list(character="date"))
    by_date <- dcast(original,ref+set+n~date,value.var="set_excess")
    by_date[,mean:=rowMeans(.SD),.SDcols=sort(unique(original$date))]
    write_precise(grouped,file.path(out,"diffbind_heldout_summary.tsv"))
    write_precise(by_date,file.path(out,"diffbind_insample_summary.tsv"))
  }
  cat("Saved six-split summaries in",out,"\n")
}
