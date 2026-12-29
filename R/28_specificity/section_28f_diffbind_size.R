# 28_specificity/section_28f_diffbind_size.R
# How large is the apparent DiffBind loss when detection and evaluation
# use separate dates? Compare with size-matched gains as a second test.
# Unit: a call class on one date or a selected tail in one of six splits.
# Inputs: 28a pooled depths, 28d peaks and quiet comparison windows.
# Outputs: tables/*/effects/diffbind_* for both observed call classes
# and independent tails of the corresponding frequency.
# Working directory: research/R
# Rscript 28_specificity/section_28f_diffbind_size.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/decimal_input.R")
source("28_specificity/relative_signal.R")
source("28_specificity/heldout_effects.R")
source("28_specificity/measure_tails.R")
source("28_specificity/binomial_counts.R")
root <- peak_result_dir("28_specificity","tables")
versions <- c("corrected","local","fixed","global")
selected_release <- Sys.getenv("BAP1_QUIET_RELEASE")
if (nzchar(selected_release)) versions <- intersect(versions,strsplit(selected_release,",",fixed=TRUE)[[1L]])
stopifnot(length(versions)>0L)
for (version in versions) {
  folder <- file.path(root,version,"null")
  out <- file.path(root,version,"effects")
  dir.create(out,showWarnings=FALSE)
  baseline <- if (version=="fixed") "corrected" else version
  dates <- readRDS(file.path(root,"pools",paste0(baseline,"_dates.rds")))
  global <- version=="global"
  peaks <- readRDS(file.path(folder,"ub_peaks.rds"))
  if (global) peaks[,T:=reparse_decimal(data.frame(T=peaks$T))$T]
  references <- if (global) c("q01","q0") else c("q01","q0","local250","local1000")
  released <- effects <- populations <- list()
  for (reference in references) {
    # 28f.1  Which dates contributed to the already selected call set? ----
    # The original calls depend on all adult dates. These descriptive
    # changes cannot serve as independent checks of the selection.
    eligible <- !peaks$cre & supported_table(peaks,dates,reference)
    for (label in c("down","up","invariant")) {
      specific <- peaks[eligible & set==label]
      score <- region_scores(specific,dates,reference)
      n <- nrow(specific)
      value <- set_change(score,rep(1,n),rep(TRUE,n),dates,global)
      released[[paste(reference,label)]] <- data.table(ref=reference,set=label,n,date=dates$date,set_excess=value)
    }

    # 28f.2  Select the corresponding frequency in each two-date half ----
    # Retain the consensus universe but do not use a peak's original call
    # to choose its rank. Count agreement after the new selection. The
    # five binomial draws here use a separate seed series starting at 7000.
    null <- reference_table(folder,"ub",reference,"primary")
    if (global) null[,T:=reparse_decimal(data.frame(T=null$T))$T]
    binomial <- binomial_peaks(peaks,dates,reference,7000L,draws=5L)
    for (minimum in c(10,25)) {
      keep <- eligible & peaks$T>=minimum
      observed <- peaks[keep]
      member <- list(loss=observed$set=="down",gain=observed$set=="up")
      fractions <- vapply(member,mean,numeric(1))
      comparison <- keep[null$peak+1L] & null$T>=minimum & supported_table(null,dates,reference)
      if (global) comparison <- comparison & !null$cre
      quiet <- null[comparison]
      simulated <- binomial[keep[binomial$peak+1L]]
      weights <- match_depth(observed$T,quiet$T)$weights
      weight_sets <- list(peaks=rep(1,nrow(observed)),primary_Tmatched=weights,binomial=rep(1,nrow(simulated)))
      sets <- list(peaks=observed,primary_Tmatched=quiet,binomial=simulated)
      populations[[paste(reference,minimum)]] <- list(peak_rows=which(keep),quiet_rows=which(comparison),
                 null_positions=which(keep[binomial$peak+1L]),weights=weights)
      for (type in names(sets)) {
        sample <- region_scores(sets[[type]],dates,reference)
        for (rank in c("raw","z")) for (direction_id in names(fractions)) {
          category <- member[[direction_id]]
          rate <- fractions[[direction_id]]
          occurrence <- if (type=="peaks") category else NULL
          result <- holdout(sample,weight_sets[[type]],dates,rank,tails=rate,global=global,
                            member=occurrence)$rows[direction==direction_id]
          label <- paste(reference,minimum,type,rank,direction_id)
          stamp <- data.table(tmin=minimum,n_universe=nrow(observed),null=type,ref=reference)
          if (global) {
            stamp[,n_diffbind_set:=sum(category)]
            result[,c("w_selected","ctrl_frag_share_all","frac_selected","held_date1","held_date2"):=NULL]
            setnames(result,"tail","frac")
            if (type=="peaks") setnames(result,c("n_in_set","precision_vs_set","recall_of_set"),
                c("n_in_diffbind_set","precision_vs_diffbind","recall_of_diffbind"))
          } else stamp[,c("n_down","n_up"):=list(sum(member$loss),sum(member$gain))]
          effects[[label]] <- cbind(stamp,result)
        }
      }
      cat(version,reference,minimum,nrow(observed),"eligible, fractions",fractions,"\n")
    }
  }
  in_sample <- rbindlist(released)
  if (global) in_sample[,part:="a_insample"]
  sized <- rbindlist(effects,use.names=TRUE,fill=TRUE)
  print(sized[ref=="q01" & rank=="raw" & tmin==10,
      .(training=mean(insample_set_excess),held=mean(held_set_excess)),by=.(null,direction)])
  write_precise(in_sample,file.path(out,"diffbind_insample_excess.tsv"))
  write_precise(sized,file.path(out,"diffbind_cutoffs.tsv"))
  write_precise(sized[,!c("cutoff","ties")],file.path(out,"diffbind_heldout_sized.tsv"))
  saveRDS(populations,file.path(out,"diffbind_populations.rds"))
  cat("Saved held-out DiffBind-size controls in",out,"\n")
}
