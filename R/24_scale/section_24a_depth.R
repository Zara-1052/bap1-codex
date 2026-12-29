# 24_scale/section_24a_depth.R
# How much does the plotting scale move adult mutant signal in every class?
# Unit: a 50 bp signal bin in each plotted track, then a library and date.
# Inputs: 02a registrations, 50 bp autosomal signals and chrX BigWigs,
# public metadata from 20a and the control classes from 22a.
# Outputs: tables/track_totals.tsv, p99 and class shifts and historical
# counterparts for the single-precision and H3K27me3 labeling errors.
# Working directory: research/R
# Rscript 24_scale/section_24a_depth.R

library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
mask_path <- file.path(repos,"mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed")
out <- "24_scale/tables"
dir.create(file.path(out,"historical"),recursive=TRUE,showWarnings=FALSE)
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
metadata <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
labels <- "22_ubiquitin/tables/labels"
sizes <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
mask <- fread(mask_path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
chromosomes <- c(mouse_autosomes,"chrX")
assays <- c(ub="H2AK119ub",ac="H3K27ac",me3="H3K27me3",atac="ATAC")
tracks <- metadata[stage=="adult" & role=="primary" & mark %in% names(assays)]
stopifnot(!anyDuplicated(tracks$track))
focus <- Sys.getenv("BAP1_SCALE_MARK")


# 24a.1  Compare how libraries were registered ----
# Numbered plotted H3K27me3 tracks 1 and 2 correspond to public samples 2
# and 1 in each genotype. Keep the initial number match to isolate the
# effect of swapped collection dates from the effect of summing precision.
sample_name <- function(mark,gt,index) {
  condition <- ifelse(gt=="ctrl","Ctrl","Mut")
  ifelse(mark=="atac",paste0("ATAC",gt,index),paste0(unname(assays[mark]),"Late",condition,index))
}
matches <- fread(file.path(out,"track_identity_chr19.tsv"))
stopifnot(!anyDuplicated(matches$track),!anyDuplicated(matches$best_public))
tracks[, original_number:=replicate]
tracks[, before:=sample_name(mark,condition,original_number)]
tracks[, after:=before]
tracks[mark!="atac", after:=matches$best_public[match(basename(path),matches$track)]]
stopifnot(!anyNA(tracks$after))
tracks[,public_number:=as.integer(sub(".*([0-9])$","\\1",after))]
tracks[, old_date:=public$collection_date[match(before,public$public_name)]]
tracks[, new_date:=public$collection_date[match(after,public$public_name)]]
print(tracks[old_date!=new_date,.(track,before,old_date,after,new_date)])

# 24a.2  Keep exactly enough of the upper tail for the 99th percentile ----
# All bins where *any* library in a mark has nonzero signal contribute,
# except the manual mask. Include chrX for the percentile calculation only.
# No random approximation is needed. The upper one percent of the unmasked
# chromosome lengths bounds the number of scores that can determine p99.
tail_size <- ceiling(sum(sizes$V2[match(chromosomes,sizes$V1)]%/%50L+1L)*.01)+2L
upper_tail <- function(x) {
  if (length(x)<=tail_size) return(x)
  first <- length(x)-tail_size+1L
  sort.int(x,partial=first)[first:length(x)]
}
full_quantile <- function(upper,n) {
  location <- 1+(n-1)*.99
  first <- floor(location)
  retained <- sort(upper)
  rank <- first-(n-length(retained))
  stopifnot(rank>=1L,rank<length(retained))
  retained[rank]+(location-first)*(retained[rank+1L]-retained[rank])
}
# A numerical compatibility check. Accumulate in the same 32-bit format
# after each addition. The old strided sums lose precision long before
# the final multiplication by 50. The main calculation uses double.
np <- reticulate::import("numpy",convert=FALSE)
add32 <- reticulate::py_get_attr(reticulate::py_get_attr(np,"add"),"accumulate")
sum_as_float <- function(values) {
  steps <- add32(np$asarray(values,dtype="float32"))
  partial <- as.numeric(reticulate::py_to_r(steps))
  float32(tail(partial,1L)*50)
}
expand_x <- function(path,chr,n) {
  z <- read_bigwig(path,chr)
  sizes <- ceiling((z$end-z$start)/50)
  idx <- rep(z$start%/%50L,sizes) + sequence(sizes)
  answer <- numeric(n)
  answer[pmin(idx,n)] <- rep(z$value,sizes)
  answer
}

# 24a.3  Integrate autosomal signal in each control-defined territory ----
# Use the last partial bin's physical width for the class integral. In
# the percentile diagnostic the original 50 bp multiplier is retained.
summary <- list()
for (mark_id in if(nzchar(focus)) focus else names(assays)) {
  info <- tracks[mark==mark_id]
  n <- nrow(info)
  top <- replicate(n,numeric(),simplify=FALSE)
  totals_32 <- totals_64 <- numeric(n)
  classes <- matrix(0,n,8L,dimnames=list(info$track,class_names))
  kept <- 0
  diagnostics <- list()
  for (chr in chromosomes) {
    size <- sizes[V1==chr,V2]
    n_bins <- size%/%50L+1L
    matrix <- vapply(seq_len(n),function(i) {
      if (chr=="chrX") return(expand_x(info$path[i],chr,n_bins))
      x <- read_track(chr,info$track[i],bins)
      if (length(x)==n_bins-1L) x <- c(x,0)
      x
    },numeric(n_bins))
    present <- matrix[,1]>0
    for (i in 2:n) present <- present | matrix[,i]>0
    excluded <- overlap_bins(mask[chrom==chr],n_bins)
    include <- present & !excluded
    kept <- kept+sum(include)
    if (chr!="chrX") {
      lab <- readRDS(file.path(labels,paste0(chr,".rds")))$lab
      active <- seq_along(lab)
      readable <- which(lab<7L)
      width <- rep(50L,length(lab))
      width[length(lab)] <- size-50L*(length(lab)-1L)
    }
    for (i in seq_len(n)) {
      signal <- matrix[,i]
      top[[i]] <- upper_tail(c(top[[i]],signal[include]))
      if (chr=="chrX") next
      total_32 <- sum_as_float(signal[readable])
      total_64 <- sum(signal[readable])*50
      totals_32[i] <- totals_32[i]+total_32
      totals_64[i] <- totals_64[i]+total_64
      sums <- rowsum(signal[active]*width,lab)
      columns <- as.integer(rownames(sums))+1L
      classes[i,columns] <- classes[i,columns]+sums[,1]
      diagnostics[[paste(chr,i)]] <- data.table(track=info$track[i],chr,n_bins,used=sum(include),
                           total_32,total_64,discrepancy=total_32/total_64-1)
    }
    cat(format(Sys.time()),mark_id,chr,sum(include),"percentile bins\n")
    rm(matrix)
    gc()
  }
  summary[[mark_id]] <- cbind(info[,.(track=basename(path),name=track,genotype=condition,replicate,before,
                                      after,old_date,new_date)],mark=unname(assays[mark_id]),
                              p99_labbins=vapply(top,full_quantile,numeric(1),n=kept),
                              readable_total=totals_64,old_total=totals_32,as.data.table(classes))
  write_precise(rbindlist(diagnostics),file.path(out,paste0(mark_id,"_chromosomes.tsv")))
  write_precise(summary[[mark_id]],file.path(out,paste0(mark_id,"_track_totals.tsv")))
}

# 24a.4  Separate swapped identities from accumulation precision ----
if (!nzchar(focus)) {
  table <- rbindlist(summary)
  table[,readable:=rowSums(.SD),.SDcols=class_names[1:7]]
  table[,quiet:=quiet_inter+quiet_genic]
  write_precise(table,file.path(out,"track_totals.tsv"))
  records <- list()
  for (version in c("historical","precision","current")) {
    columns <- table[,.(mark,track,public_name=if(version=="current") after else before,genotype,
                        date=if(version=="current") new_date else old_date,p99_labbins,
                        readable_total=if(version=="historical") old_total else readable_total)]
    offsets <- columns[,.(offset=log2(mean(readable_total[genotype=="mut"])/
                                      mean(readable_total[genotype=="ctrl"]))),by=.(mark,date)]
    records[[version]] <- cbind(version=version,offsets)
    if (version!="precision") {
      dest <- if (version=="current") out else file.path(out,"historical")
      write_precise(columns,file.path(dest,"p99_other_marks.tsv"))
      write_precise(offsets,file.path(dest,"p99_other_marks_offsets.tsv"))
    }
  }
  changes <- dcast(rbindlist(records),mark+date~version,value.var="offset")
  changes[, c("precision_change","date_change"):=list(precision-historical,current-precision)]
  print(changes)
  write_precise(changes,file.path(out,"scale_corrections.tsv"))
}
cat("Saved percentile and class sums in",out,"\n")
