# 65_gst_runs/section_65gb01_consensus.R
# Are February and August two experiments, or two selections from the same peaks?
# Unit    A component of overlapping sample BED rows with its library support.
# Inputs  Fall 2025 adult sample sheet, 14 subtracted peak BEDs, earlier consensus
#         BEDs, 65ga07 matches and both adult table releases.
# Outputs 65_gst_runs/tables/ consensus_check.tsv, adult_consensus.rds,
#         aug_region_origin.tsv, gap_support.tsv, aug_profile.tsv, peak_rules.tsv,
#         candidate_widths.tsv, consensus_inputs.tsv, august_unmatched.tsv,
#         first_center_rule.tsv and center_discrepancies.tsv.gz.
# From research/R in mariner_env on EC2 run
# Rscript 65_gst_runs/section_65gb01_consensus.R

suppressPackageStartupMessages(library(data.table))
source("65_gst_runs/input_tables.R")
sheet_path <- file.path(drive,"workdir/DPA/samplesheets/MeCP2_adult_Fall2025.csv")
sheet <- fread(sheet_path)
original <- Sys.getenv("GST_PEAKS","/data/rs_256/workdir/blklist_subtract/subtracted_bedfiles")
matches <- read_gst("identity_columns.tsv")
lib <- gst_libraries()
aug <- read_results("aug",key)
feb <- read_results("feb",key)
prediction <- matches[matches$table=="aug",]
library_row <- match(prediction$best_bam,lib$short)
stopifnot(identical(prediction$column,sheet$SampleID),identical(lib$bam[library_row],sheet$bamReads),
          all(lib$genotype[library_row]==sheet$Condition),!anyDuplicated(sheet$Peaks))
sheet$sha256 <- vapply(sheet$Peaks,function(path) digest::digest(file=path,algo="sha256"),"")
write_precise(sheet,file.path(run_tables,"consensus_inputs.tsv"))
print(sheet[,.(SampleID,Factor,Condition,Replicate)])

# 1. The sample peaks are reported as 0-based BED starts. Resolve
# overlapping or book-ended intervals, counting a library once even
# if it supplies multiple peaks to a connected component.
raw_peaks <- function(path,i) {
  x <- fread(path,header=FALSE,select=c(1,2,3,7,9),
             col.names=c("chrom","start","end","fe","q"),showProgress=FALSE)
  stopifnot(all(x$start<x$end))
  x[,sample_id:=i]
}
peaks <- rbindlist(lapply(seq_len(nrow(sheet)),function(i) raw_peaks(sheet$Peaks[i],i)))
setorder(peaks,chrom,start,end)
print(peaks[1:4])
# A gap of zero joins touching BED intervals. A gap of -1 requires
# at least one overlapping base. The union is unchanged by applying
# the same merging operation first within each contributing sample.
components <- function(p,gap=0L,detail=FALSE) {
  x <- copy(p)
  x[,component:=cumsum(start>shift(cummax(end),fill=-10000L)+gap),by=chrom]
  x[,first_vote:=as.integer(!duplicated(x,by=c("chrom","component","sample_id")))]
  if (!detail) return(x[,.(start=min(start),end=max(end),n=sum(first_vote)),by=.(chrom,component)])
  x[,.(start=min(start),end=max(end),n=sum(first_vote),
       max_fe=max(fe),max_q=max(q),n_peaks=.N),by=.(chrom,component)]
}
# For sorted, disjoint components, find the last start at or before
# the query's first base. Count all overlaps using both endpoints.
measure_overlap <- function(candidates,query) {
  counts <- integer(nrow(query))
  inside <- logical(nrow(query))
  for (ch in unique(query$chrom)) {
    i <- which(query$chrom==ch)
    d <- candidates[candidates$chrom==ch,]
    if (!nrow(d)) next
    n <- findInterval(query$start[i],d$start)
    inside[i] <- n>0 & query$end[i]<=c(-Inf,d$end)[n+1L]
    counts[i] <- findInterval(query$end[i]-1L,d$start)-findInterval(query$start[i],d$end)
  }
  data.frame(counts,inside)
}
key_of <- function(d,shift=0L) paste(d$chrom,d$start+shift,d$end,sep="/")
a <- data.frame(chrom=aug$seqnames,start=aug$start-1L,end=aug$end)
centers <- (feb$start+feb$end)%/%2L
f <- data.frame(chrom=feb$seqnames,start=centers-1L,end=centers)
aug_bed <- key_of(a)
aug_direct <- key_of(a,1L)

# 2. The first attempt compared converted August starts to raw BED
# starts. The intended February test uses one central base. In the
# original pandas assign(), the second expression read the newly
# assigned start, lengthening the test interval toward the right.
# Compare both rules separately on every set and support threshold.
historical <- f
historical$end <- (historical$start+feb$end)%/%2L
changed <- old_tests <- list()
print(summary(historical$end-historical$start))
sets <- list(all14=seq_len(nrow(sheet)),P90_2v2=which(sheet$Factor=="MeCP2_P90"),
             "250917_5v5"=which(sheet$Factor=="MeCP2_adult"))
summary <- list()
for (label in names(sets)) {
  pool <- components(peaks[sample_id %in% sets[[label]]],detail=TRUE)
  if(label=="all14") full <- pool
  for (required in 1:4) {
    candidate <- pool[n>=required]
    hit <- measure_overlap(candidate,f)
    summary[[paste(label,required)]] <- data.frame(samples=label,n_samples=length(sets[[label]]),
      minOverlap=required,n_regions=nrow(candidate),exact_match_aug=sum(aug_bed %in% key_of(candidate)),
      aug_regions=nrow(a),feb_centres_inside=sum(hit$counts>0),feb_windows=nrow(f))
    test <- paste(label,required)
    longer <- measure_overlap(candidate,historical)
    old_tests[[test]] <- summary[[test]]
    old_tests[[test]]$feb_centres_inside <- sum(longer$counts>0)
    k <- which((longer$counts>0)!=(hit$counts>0))
    if (length(k)) changed[[test]] <- data.frame(samples=label,minOverlap=required,
       feb_id=k-1L,feb[k,key],tested_start0=f$start[k],historical_end=historical$end[k],
       midpoint_end=f$end[k],historical_hits=longer$counts[k],midpoint_hits=hit$counts[k])
  }
}
all_sets <- rbindlist(summary)
print(all_sets)
write_precise(all_sets,file.path(run_tables,"consensus_check.tsv"))
write_precise(rbindlist(old_tests),file.path(run_tables,"first_center_rule.tsv"))
write_precise(rbindlist(changed),file.path(run_tables,"center_discrepancies.tsv.gz"))

# 3. Two lab consensus exports and four peak score cutoffs were also
# proposed. Distinguish overlap, containment and identical coordinates.
describe_match <- function(label,d) {
  hit <- measure_overlap(d,a)
  data.frame(candidate=label,n_regions=nrow(d),exact=sum(aug_bed %in% key_of(d)),
     exact_shift1=sum(aug_bed %in% key_of(d,1L)),aug_overlapping=sum(hit$counts>0),
     aug_contained=sum(hit$inside),aug_n=nrow(a),exact_direct=sum(aug_direct %in% key_of(d)))
}
consensus_files <- c("P90_MeCP2_consensus.bed","adult_MeCP2_consensus_v2.bed")
earlier <- lapply(seq_along(consensus_files),function(i) {
  d <- fread(file.path(original,consensus_files[i]),header=FALSE,select=1:3,col.names=c("chrom","start","end"))
  d[,sample_id:=i]
  setorder(d,chrom,start,end)
  d
})
widths <- rbindlist(lapply(seq_along(earlier),function(i) {
  x <- earlier[[i]]
  data.frame(file=consensus_files[i],n=nrow(x),median=median(x$end-x$start),max=max(x$end-x$start))
}))
union <- rbindlist(earlier)
setorder(union,chrom,start,end)
tests <- list(describe_match("all14 default consensus minOverlap2",full[n>=2]),
   describe_match(consensus_files[1],components(earlier[[1]])),
   describe_match(consensus_files[2],components(earlier[[2]])),
   describe_match("union of the two lab consensus BEDs, merged",components(union)))
filters <- data.frame(field=c("q","q","fe","fe"),cutoff=c(2,3,3,4))
for (i in seq_len(nrow(filters))) {
  flag <- peaks[[filters$field[i]]]>=filters$cutoff[i]
  d <- components(peaks[flag])
  for (required in 2:3) {
    name <- sprintf("per-sample %s>=%d, consensus minOverlap%d",filters$field[i],filters$cutoff[i],required)
    tests[[name]] <- describe_match(name,d[n>=required])
  }
}
origin <- rbindlist(tests)
print(origin)
write_precise(origin,file.path(run_tables,"aug_region_origin.tsv"))
write_precise(widths,file.path(run_tables,"candidate_widths.tsv"))

# 4. Compare direct starts, the initial shifted starts and nine choices
# of merge distance. Keep the historical one-base-gap profile separate
# from the zero-gap model. 65gb01b checks the strict-overlap alternative.
gaps <- profiles <- rules <- list()
for (gap in c(-1L,0L,1L,2L,50L,100L,250L,500L,1000L)) {
  d <- if (gap==0L) copy(full) else components(peaks,gap,detail=TRUE)
  d[,in_aug:=key_of(d) %in% aug_direct]
  d[,converted:=key_of(d) %in% aug_bed]
  d[,width:=end-start]
  for (required in c(1,2,3,4,5,7)) {
    k <- d[n>=required]
    gaps[[paste(gap,required)]] <- data.frame(gap,minOverlap=required,n=nrow(k),
       exact=sum(k$converted),direct=sum(k$in_aug),median_width=median(k$width))
  }
  if (gap %in% 0:1) {
    k <- d[n>=2]
    for (field in c("width","n","max_fe","max_q","n_peaks")) for (kept in c(FALSE,TRUE)) {
      x <- k[[field]][k$in_aug==kept]
      profiles[[paste(gap,field,kept)]] <- data.frame(gap,field,kept,n=length(x),mean=mean(x),sd=sd(x),
          min=min(x),q25=quantile(x,.25,names=FALSE),median=median(x),q75=quantile(x,.75,names=FALSE),max=max(x))
    }
    for (field in c("width","n")) for (cut in (if(field=="width") c(1000,800) else c(7,10,14))) {
      yes <- k[[field]]>=cut
      rules[[paste(gap,field,cut)]] <- data.frame(gap,field,cut,kept=sum(yes),
         in_aug=sum(yes & k$in_aug),outside=sum(!yes & k$in_aug))
    }
    if(gap==0L) {
      saveRDS(as.data.frame(k),file.path(run_tables,"adult_consensus.rds"))
      omitted <- aug[!aug_direct %in% key_of(k),]
      write_precise(omitted,file.path(run_tables,"august_unmatched.tsv"))
    }
  }
  cat(gap,nrow(d),"components,",sum(d$in_aug),"direct matches\n")
}
write_precise(rbindlist(gaps),file.path(run_tables,"gap_support.tsv"))
write_precise(rbindlist(profiles),file.path(run_tables,"aug_profile.tsv"))
write_precise(rbindlist(rules),file.path(run_tables,"peak_rules.tsv"))
cat("Saved consensus membership and",nrow(omitted),"unmatched August regions in",run_tables,"\n")
