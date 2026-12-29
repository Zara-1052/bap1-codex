# 28_specificity/section_28d_expected_counts.R
# What spread in relative coverage is expected when a quiet window has
# the same observed depth, or when only counting noise is allowed?
# Unit: a quiet window or a peak-specific binomial realization.
# Inputs: 28a pools and offsets, 28b peaks and 28c sampled starts.
# Outputs: tables/*/null/ observed quiet counts, offsets, all binomial
# draws, and measured rather than nominal non-N widths.
# Working directory: research/R
# Rscript 28_specificity/section_28d_expected_counts.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/decimal_input.R")
source("22_ubiquitin/bin_annotations.R")
source("27_esc/window_features.R")
source("28_specificity/relative_signal.R")
source("28_specificity/binomial_counts.R")
root <- peak_result_dir("28_specificity","tables")
pools <- file.path(root,"pools")
displaced <- readRDS(file.path(pools,"displaced_bins.rds"))
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
cre <- read_bed(file.path(repos,"mariner_hi-c/tads/cre_artifact_blacklist.bed"))
releases <- c("corrected","local","fixed","global","float32","width_only")
selected_release <- Sys.getenv("BAP1_QUIET_RELEASE")
if (nzchar(selected_release)) releases <- intersect(releases,strsplit(selected_release,",",fixed=TRUE)[[1L]])
stopifnot(length(releases)>0L)

# 28d.1  Establish genomic addresses for each placement ----
# A genomic window may be longer than 50 times the number of quiet
# bins, but its span cannot include another readable class. The
# endpoint's final base is excluded as in the original peak counts.
for (release in releases) {
  directory <- file.path(root,release)
  # Keep the originally sampled coordinates in a separate correction.
  # A small change to the number of possible starts otherwise moves
  # nearly every random window even under the same generator seed.
  sample_source <- if (release=="fixed") "local" else release
  baseline <- if (release=="fixed") "corrected" else release
  out <- file.path(directory,"null")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  dates <- readRDS(file.path(pools,paste0(baseline,"_dates.rds")))
  later <- baseline %in% c("local","corrected")
  refs <- if(later) c("q01","q0","local250","local1000") else c("q01","q0")
  keys <- c("me3_q01","me3_q0","ub_q01","ub_q0")
  proposals <- rbindlist(lapply(keys,function(k) readRDS(file.path(root,sample_source,"placement",paste0(k,".rds")))))
  windows <- proposals[placed==TRUE,.(peak,chrom,start,end,quiet_bins,draw,universe,space,kind)]
  windows[,row:=.I]
  windows[,cre:=interval_counts(windows,cre)>0L]
  if (later) stopifnot(!any(windows$cre))
  status <- windows[,.(n=.N,mean_bins=mean(quiet_bins),one_bin=sum(quiet_bins==1L),cross_cre=sum(cre)),
                    by=.(universe,space,kind)]
  print(status)
  write_precise(status,file.path(out,"window_sizes.tsv"))

  # 28d.2  Count quiet molecules and the surrounding references ----
  # The published denominator treated each readable bin as 50 full
  # bases. Keep its exact non-N contribution for the density correction.
  rows <- list()
  for (chr in mouse_autosomes) {
    x <- windows[chrom==chr]
    if (!nrow(x)) next
    bins <- readRDS(file.path(pools,paste0(chr,".rds")))
    if (release=="local") bins <- historical_mask(bins,chr,displaced)
    left <- x$start%/%50L
    right <- x$end%/%50L
    # A physical span may contain unreadable gaps. Confirm that each
    # placed interval includes exactly its prescribed number of quiet bins.
    observed <- sum_ranges(c(0L,cumsum(as.integer(bins$lab)<7L)),left,right)
    if (any(observed!=x$quiet_bins)) {
      print(x[which(observed!=x$quiet_bins)[1L]])
      stop("Quiet window contains an intervening readable peak or crosses a chromosome")
    }
    amount <- numeric(nrow(x))
    for (kind in c("q01","q0")) {
      available <- quiet_bins(bins,kind,baseline)
      select <- x$space==kind
      stopifnot(all(sum_ranges(c(0L,cumsum(available)),left[select],right[select])==x$quiet_bins[select]))
      fraction <- bins$rf
      fraction[!available] <- 0
      cumulative <- c(0,as.numeric(reticulate::py_to_r(np$cumsum(fraction,dtype="float64"))))
      amount[select] <- sum_ranges(cumulative,left[select],right[select])*50
    }
    x[,true_bp:=amount]
    x[,readable_bp:=quiet_bins*50L]
    values <- measure_intervals(left,right,bins,dates,baseline)
    rows[[chr]] <- cbind(x,values)
    cat(format(Sys.time()),release,chr,nrow(x),"windows\n")
    gc(verbose=FALSE)
  }
  null <- rbindlist(rows)[order(row)]
  stopifnot(identical(null$row,seq_len(nrow(windows))),all(null$true_bp>0L))
  saveRDS(null[,.(peak,chrom,start,end,universe,space,kind,draw,true_bp,readable_bp)],file.path(out,"widths.rds"))
  # The successful local analysis re-read a TSV after the first pass.
  # Preserve that rounding before doing any ranking or random sampling.
  # Earlier global calculations used in-memory doubles instead.
  for (family in c("me3","ub")) for (space_id in c("q01","q0")) for (variant in c("primary","samewidth")) {
    t <- null[universe==family & space==space_id & kind==variant,!c("row","universe","space","kind")]
    if (later) {
      columns <- grep("^off_|^T$",names(t),value=TRUE)
      t[,(columns):=as.data.table(reparse_decimal(t[,columns,with=FALSE]))]
    }
    saveRDS(t,file.path(out,paste0(family,"_",space_id,"_",variant,".rds")))
  }

  # 28d.3  Resample within a peak, holding its date-specific totals fixed ----
  # The local specification excludes rows without a supported offset.
  # Counterpart windows have actual counts. Only this last branch uses
  # the binomial model for the mutant fraction.
  for (family in c("me3","ub")) {
    table <- readRDS(file.path(root,baseline,paste0("peaks_",family,".rds")))
    if (later) {
      fields <- grep("^off_|^T$|^readable_bp$",names(table),value=TRUE)
      table[,(fields):=as.data.table(reparse_decimal(table[,fields,with=FALSE]))]
    }
    saveRDS(table,file.path(out,paste0(family,"_peaks.rds")))
    for (j in seq_along(refs)) {
      seed <- 5000L+50L*(family=="ub")+7L*(j-1L)
      draws <- if(later) 5L else 10L
      simulated <- binomial_peaks(table,dates,refs[j],seed,draws)
      saveRDS(simulated,file.path(out,paste0(family,"_",refs[j],"_binomial.rds")))
      cat(family,refs[j],nrow(simulated),"binomial observations\n")
    }
  }
  cat("Saved sampled and simulated counts in",out,"\n")
}
