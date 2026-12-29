# 27_esc/section_27g_mouse_counts.R
# How many fragments can support the control, perturbation and spike ratios?
# Unit: an autosomal 5 kb window, a checked library or a control-IP pair.
# Inputs: 27a identities, 27e fragment endpoints and fly counts, 27f
# window and peak definitions. The pilot uses both mouse references.
# Outputs: tables/counts/ with four count vectors per library, reference
# QC, separate IP peak overlap and the twelve- and thirteen-file checks.
# Working directory: research/R
# Rscript 27_esc/section_27g_mouse_counts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/paired_alignments.R")
source("27_esc/window_features.R")
root <- "27_esc/tables"
out <- file.path(root,"counts")
dir.create(out,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archive <- file.path(work,"retained/polycomb/conway")
roster <- fread(file.path(root,"sources/empty_vector.tsv"))
depth <- fread(file.path(root,"species/assignment_totals.tsv"))
grid <- readRDS(file.path(root,"regions/grid.rds"))
peaks <- readRDS(file.path(root,"regions/autosomal_peaks.rds"))
sizes <- fread("04_reference/tables/sequence.tsv")
autosomes <- paste0("chr",1:19)
genome_bp <- sum(sizes[chrom %in% autosomes,as.numeric(length)])
profiles <- c(hard=archive,full=file.path(archive,"full"))
modes <- c("all","distinct","half_A","half_B")

# 27g.1  Count all midpoints and three alternative fragment sets ----
# Alternate sampling strata, starting at stratum zero in half A. A
# partial chromosome tail has no full window and is recorded separately.
# Two single-window comparisons per chromosome guard against an offset.
count_library <- function(f) {
  tally <- matrix(0L,nrow(grid),length(modes),dimnames=list(NULL,modes))
  checks <- 0L
  tails <- list()
  for (i in seq_along(autosomes)) {
    chr <- autosomes[i]
    index <- which(grid$chrom==chr)
    d <- f[ch==i]
    even <- d$stratum%%2L==0L
    keep <- list(all=rep(TRUE,nrow(d)),distinct=!d$duplicate,half_A=even,half_B=!even)
    for (mode in modes) {
      y <- d$mid[keep[[mode]]]
      stopifnot(all(y>=0 & y<sizes[chrom==chr,length]))
      location <- y%/%5000L+1L
      bins <- tabulate(location,nbins=length(index))
      last <- sum(location>length(index))
      stopifnot(sum(bins)+last==length(y))
      tally[index,mode] <- bins
      for (k in length(index)%/%c(3L,2L)+1L) {
        direct <- sum(y>=grid$start[index[k]] & y<grid$end[index[k]])
        stopifnot(direct==bins[k])
        checks <- checks+1L
      }
      tails[[paste(chr,mode)]] <- data.table(chrom=chr,mode,unplaced=last)
    }
  }
  stopifnot(all(tally[,"all"]==tally[,"half_A"]+tally[,"half_B"]),
            all(tally[,"all"]>=tally[,"distinct"]))
  list(counts=tally,excluded=rbindlist(tails),checks=checks)
}

# 27g.2  How much of this assay is inside its own deposited peaks? ----
# Count every called peak for the support calculation. Use the union
# of peaks for the coverage ratio to avoid double counting a midpoint.
peak_support <- function(f,d) {
  if (is.null(d)) return(data.table(called=NA_integer_,nonzero=NA_integer_,bp_called=NA_integer_,
         n_in_peaks=NA_integer_,peak_fraction=NA_real_,peak_bp_fraction=NA_real_,coverage_ratio=NA_real_))
  y <- d[,.(chrom,start,end)][order(chrom,start,end)]
  y[,new_group:=start>shift(cummax(end),fill=-1L),by=chrom]
  y[,group:=cumsum(new_group)]
  union <- y[,.(chrom=chrom[1L],start=min(start),end=max(end)),by=group]
  stopifnot(all(interval_counts(union,union)==1L))
  occupied <- nonzero <- 0L
  for (i in seq_along(autosomes)) {
    chr <- autosomes[i]
    positions <- sort.int(f[ch==i,mid],method="radix")
    count <- function(x) findInterval(x$end,positions,left.open=TRUE)-findInterval(x$start,positions,left.open=TRUE)
    nonzero <- nonzero+sum(count(y[chrom==chr])>0L)
    occupied <- occupied+sum(count(union[chrom==chr]))
  }
  bp <- sum(union$end-union$start)
  stopifnot(bp>0L,occupied<=nrow(f))
  data.table(called=nrow(y),nonzero=nonzero,bp_called=bp,n_in_peaks=occupied,
             peak_fraction=occupied/nrow(f),peak_bp_fraction=bp/genome_bp,
             coverage_ratio=(occupied/nrow(f))/(bp/genome_bp))
}

# 27g.3  Aggregate on the matched reference for each run ----
# The fourteen EV files use the full mouse genome. Only one WT input
# and one WT H3K36me2 profile have a separate hard-masked measurement.
quality <- omitted <- list()
for (version in names(profiles)) {
  dir.create(file.path(out,version),showWarnings=FALSE)
  libraries <- if (version=="hard") roster[step<2L] else roster
  for (i in seq_len(nrow(libraries))) {
    r <- libraries[i]
    f <- readRDS(file.path(root,"species",version,paste0(r$gsm,".rds")))
    measurement <- count_library(f)
    all <- measurement$counts[,"all"]
    ok <- !grid$masked
    peak <- peak_support(f,peaks[[r$gsm]])
    meta <- depth[reference==version & gsm==r$gsm]
    assignment <- jsonlite::fromJSON(file.path(profiles[[version]],"read_meta",paste0(r$run_accession,"_complete.json")))
    details <- as.data.table(assignment)
    # The 27e measurements supply raw and unique denominators. The
    # remaining mapper categories are the per-stage source receipts.
    stopifnot(nrow(meta)==1L,meta$autosomes==nrow(f),meta$unique_endpoints==sum(!f$duplicate))
    for (field in c("mouse_only","fly_only","autosomes","unique_endpoints","median_span"))
      details[,(field):=meta[[field]]]
    details[,source:=sha256]
    id <- paste(version,r$gsm)
    quality[[id]] <- cbind(reference=version,details,
      data.table(n_bins=nrow(grid),unmasked=sum(ok),placed=sum(all),
        usable=sum(all[ok]),zero=sum(all[ok]==0L),mean=mean(all[ok]),checks=measurement$checks),
      meta[,.(fly_min,fly_max,n_A,n_B)],peak)
    omitted[[id]] <- cbind(reference=version,gsm=r$gsm,measurement$excluded)
    saveRDS(measurement$counts,file.path(out,version,paste0(r$gsm,".rds")))
    cat(version,r$gsm,meta$autosomes,"autosomal fragments,",sum(all[ok]),"usable\n")
  }
}

# 27g.4  The input controls the mouse-to-fly ratio ----
# Use every accepted mouse contig in this scalar, including sex
# chromosomes. The autosomal window model uses an autosomal denominator.
raw <- rbindlist(quality,use.names=TRUE,fill=TRUE)
inputs <- raw[,.(reference,input=gsm,input_gsm=gsm,input_mouse_only=mouse_only,input_fly_only=fly_only,
                 input_autosomes=autosomes,input_unique_endpoints=unique_endpoints)]
stopifnot(!anyDuplicated(inputs,by=c("reference","input")))
qc <- merge(raw,inputs,by=c("reference","input"),all.x=TRUE,sort=FALSE)
qc[,order:=match(gsm,roster$gsm)]
setorder(qc,reference,order)
stopifnot(nrow(qc)==nrow(raw),!anyNA(qc$input_gsm),min(qc$fly_only)>0)
qc[,mouse_to_fly:=mouse_only/fly_only]
qc[,control_ratio:=input_mouse_only/input_fly_only]
qc[,rx:=mouse_to_fly/control_ratio]
qc[,spike_support:=pmin(fly_only,input_fly_only)]
print(qc[,.(reference,gsm,mouse_only,fly_only,rx,spike_support)])
write_precise(qc[reference=="hard",!c("reference","order","profile","reference_sha")],
              file.path(out,"conway_hard_pilot_qc.tsv"))
available <- qc[reference=="full",!c("reference","order")]
write_precise(available[1:2],file.path(out,"conway_pilot_qc.tsv"))
available[,paired:=TRUE]
write_precise(available,file.path(out,"conway_ev_available.tsv"))
write_precise(available[paired==TRUE],file.path(out,"conway_ev_qc.tsv"))
write_precise(rbindlist(omitted),file.path(out,"unplaced.tsv"))

# Before all profiles arrived, the twelve available runs omitted the
# two knockout H3K27me3 libraries. A proposed thirteen-file branch
# excluded the unmatched second WT profile. Never pair it twice.
first12 <- merge(roster[step<12L,.(gsm,cell,mark)],available,by="gsm",sort=FALSE)
stopifnot(!any(first12$cell=="vec_ko" & first12$mark=="tri"))
prepared <- first12[,.(gsm,run,cell,mark,selected,used,mapped=autosomes,placed,usable,checked=checks,source_sha=source)]
write_precise(prepared,file.path(out,"conway_ev_preparation.tsv"))
thirteen <- copy(available[1:13])
thirteen[,paired:=gsm!="GSM5315895"]
write_precise(thirteen,file.path(out,"planned_thirteen.tsv"))
cat("Saved full and pilot counts in",out,"\n")
