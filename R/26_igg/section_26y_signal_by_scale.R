# 26_igg/section_26y_signal_by_scale.R
# How similar are control and antibody profiles at the level of
# chromatin class, a 10 kb neighborhood and a full megabase?
# Unit: a 50 bp bin, then a track-specific sum at three scales.
# Inputs: 26r measured IgG areas, adult plotted ub tracks and the
# 22a labels and chromosome-specific exclusions retained in 28a.
# Outputs: tables/coverage/ track measurements, caps and coverage
# totals, used in 26z for across-track comparisons.
# Working directory: research/R
# Rscript 26_igg/section_26y_signal_by_scale.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_igg/signal_integral.R")
base <- "26_igg/tables"
out <- file.path(base,"coverage")
dir.create(out,showWarnings=FALSE)
pools <- "28_specificity/tables/pools"
tracks <- c(igg_paths(),ub_paths())
chosen <- Sys.getenv("BAP1_IGG_TRACKS")
if (nzchar(chosen)) tracks <- tracks[strsplit(chosen,",",fixed=TRUE)[[1L]]]
stopifnot(!anyNA(tracks))
reference <- fread("04_reference/tables/sequence.tsv")
lengths <- setNames(reference$length,reference$chrom)

# 26y.1  Make the distinction between readable and quiet explicit ----
# The 1 Mb quiet sum excludes both artifact lists. The all-readable
# sum at either scale includes every class except unreadable.
annotation <- list()
for (chr in mouse_autosomes) {
  x <- readRDS(file.path(pools,paste0(chr,".rds")))
  label <- as.integer(x$lab)
  mask <- x$blacklist | x$cre
  stopifnot(length(label)==ceiling(lengths[chr]/50))
  annotation[[chr]] <- list(label=x$lab,mask=mask,readable=label<7L,
            quiet=label<2L & !mask,rf=x$rf)
}
rm(x,label,mask)
cat(sum(vapply(annotation,function(x)sum(x$mask),numeric(1L))),"total excluded bins before readability\n")

# Keep unrepresented groups as zeros. Coordinates are zero-based.
bin_totals <- function(values,id,eligible,n) {
  selected <- rowsum(as.numeric(values[eligible]),id[eligible],reorder=FALSE)
  x <- numeric(n)
  x[as.integer(rownames(selected))+1L] <- selected[,1L]
  x
}

# 26y.2  Recover per-bin signal from the original plotted tracks ----
# The IgG tracks already have exact 50 bp integrals. Verify the native
# ub grid before using an interval integral at those same boundaries.
track_signal <- function(name,path,chr,n) {
  if (name %in% names(igg_paths()))
    return(as.numeric(readRDS(file.path(base,"identity/bins",paste0(name,"_",chr,".rds")))))
  region <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,lengths[chr]))
  runs <- rtracklayer::import.bw(path,which=region)
  d <- data.table(start=IRanges::start(runs)-1L,end=IRanges::end(runs),value=runs$score)
  stopifnot(all(d$start%%50L==0L),all(d$start==shift(d$end,fill=0L)),
            tail(d$end,1L)==lengths[chr])
  diff(at_boundary(coverage_curve(d),(0:n)*50))
}

for (name in names(tracks)) {
  by_chr <- measurements <- classes <- list()
  path <- tracks[[name]]
  for (chr in mouse_autosomes) {
    x <- annotation[[chr]]
    n <- length(x$label)
    values <- track_signal(name,path,chr,n)
    stopifnot(length(values)==n,all(is.finite(values)))
    by_chr[[chr]] <- values
    # Preserve the last partial windows, denominators and both masks
    # so missing signal and unmeasured territory remain distinguishable.
    id <- seq_len(n)-1L
    kb <- id%/%200L
    mb <- id%/%20000L
    nk <- max(kb)+1L
    nm <- max(mb)+1L
    kb10 <- data.table(chrom=chr,kb10=seq_len(nk)-1L,
                readable_bp=50L*tabulate(kb[x$readable]+1L,nk),
                signal=bin_totals(values,kb,x$readable,nk))
    megabase <- data.table(chrom=chr,mb=seq_len(nm)-1L,
            quiet_bp=50L*tabulate(mb[x$quiet]+1L,nm),readable_bp=50L*tabulate(mb[x$readable]+1L,nm),
            mean_rf=as.numeric(rowsum(x$rf,mb,reorder=FALSE))/tabulate(mb+1L,nm),
            quiet=bin_totals(values,mb,x$quiet,nm),readable=bin_totals(values,mb,x$readable,nm))
    measurements[[chr]] <- list(kb=kb10,mb=megabase)
    cat(format(Sys.time()),name,chr,sum(values),"signal × bp\n")
  }

  # 26y.3  Cap using the nonzero readable bins outside both exclusions ----
  # Set the cap separately in each track, using a genome-wide percentile.
  # The independent 26aa check includes zeros in an alternate cap.
  eligible <- lapply(mouse_autosomes,function(chr) {
    x <- annotation[[chr]]
    y <- by_chr[[chr]]
    y[x$readable & !x$mask & y>0]
  })
  positive <- unlist(eligible,use.names=FALSE)
  cap <- quantile(positive,.9999,names=FALSE,type=7L)
  details <- data.table(track=name,positive=length(positive),cap=cap,above=sum(positive>cap))
  rm(eligible,positive)
  print(details)
  totals <- list()
  for (variant in c("all_readable","no_blacklist_cre","no_blacklist_cre_capped")) {
    prior <- numeric(7L)
    for (chr in mouse_autosomes) {
      x <- annotation[[chr]]
      y <- by_chr[[chr]]
      keep <- x$readable
      if (variant!="all_readable") keep <- keep & !x$mask
      if (variant=="no_blacklist_cre_capped") y <- pmin(y,cap)
      group <- as.integer(x$label)
      # Preserve the whole-genome running sum for each class. Starting
      # a separate double sum at zero on each chromosome can perturb a
      # large control class by about 0.02 coverage units times bp.
      prior <- as.numeric(rowsum(c(prior,y[keep]),c(0:6,group[keep]),reorder=FALSE))
      classes[[paste(variant,chr)]] <- data.table(variant,track=name,chrom=chr,cls=class_names[1:7],
         bins=tabulate(group[keep]+1L,7L),signal=bin_totals(y,group,keep,7L))
    }
    totals[[variant]] <- data.table(variant,track=name,cls=class_names[1:7],signal=prior)
  }
  total <- rbindlist(classes)
  areas <- list(cap=details,classes=total,genome=rbindlist(totals),kb=rbindlist(lapply(measurements,"[[","kb")),
                mb=rbindlist(lapply(measurements,"[[","mb")))
  saveRDS(areas,file.path(out,paste0(name,".rds")))
  cat("Saved tracks, class totals and windows for",name,"in",out,"\n")
  rm(by_chr,measurements,areas)
  gc(verbose=FALSE)
}
