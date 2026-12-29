# 29_visibility/section_29v05_completed_mappings.R
# Which paired archive spots were retained and did both references see them?
# Unit    one retained spot per run, with mapping outcomes recorded for both references
# Inputs  29v02–03, retained Parquet and processing receipts, original mapper and trim logs
# Outputs 29_visibility/tables/ mapping_receipts.tsv, trim_receipts.tsv and mapping_chunks.tsv
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v05_completed_mappings.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
source("29_visibility/map_same_mates.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
log_dir <- "../investigations/polycomb/logs"
out <- "29_visibility/tables"
index_file <- file.path(out,"mask_h3k27_indices.tsv")
indices <- fread(index_file)
panel <- fread(file.path(out,"mask_h3k27_libraries.tsv"),integer64="double")
spans <- fread(file.path(out,"ranges.tsv"))
status <- fread(file.path(out,"availability.tsv"))
roster <- panel[run_accession %in% status[completed==TRUE,run]]
archive <- mask_files(work)
contigs <- fread("04_reference/tables/sequence.tsv")
bounds <- contigs$length[match(mask_contigs[1:19],contigs$chrom)]
reader <- mask_hash(file.path(archive,"mask_pairs"))

# 29v05.1  Identify the stopping point before reading any assay signal ----
# The closeout record fixes the last paired library. Its ESC
# profile limit was revised separately from this assay.
limits <- fread(file.path(log_dir,"closeout_limits.tsv"))
stopifnot(identical(roster$run_accession,head(panel$run_accession,nrow(roster))),
    all(limits$mask_terminal==tail(roster$run_accession,1L)))
print(panel[!run_accession %in% roster$run_accession,.(run_accession,condition,rep,stage)])
paths <- list.files(log_dir,pattern="^mask_(step_[[:digit:]]+|first_archive|first_trim)[.]log$",full.names=TRUE)
messages <- lapply(paths,readLines,warn=FALSE)
names(messages) <- basename(paths)
matching_log <- function(text) {
  at <- vapply(messages,function(lines) any(grepl(text,lines,fixed=TRUE)),TRUE)
  if (sum(at)!=1L) stop("Unexpected log count for ",text)
  names(messages)[at]
}
receipt <- function(id,kind)
  jsonlite::read_json(file.path(archive,paste0(id,"_",kind,".json")),simplifyVector=TRUE)

# 29v05.2  Verify actual paired selections and identify verified archive bytes ----
# Compare the regenerated ranges to every recorded interval.
# The selected and filtered FASTQs are no longer available as
# complete files, so retain their original digests separately.
trim_record <- function(r) {
  id <- r$run_accession
  intervals <- spans[run==id]
  t <- receipt(id,"trim")
  qc <- t$summary
  stopifnot(id==t$run,t$source_md5==r$md5,t$seed==64863L,t$strata==16L,
        t$n==sum(intervals$n),all(t$ranges==as.matrix(intervals[,.(stratum,start,end)])),
        qc$before_filtering$total_reads==2*t$n,qc$before_filtering$total_bases==202*t$n,
        qc$after_filtering$total_reads==2*t$after_pairs,sum(unlist(t$filtering))==2*t$n)
  validated <- matching_log(paste(id,"normalized SRA bytes and MD5",sprintf("%.0f",r$size),r$md5))
  trim <- matching_log(paste(id,"posttrim",t$after_pairs,"checksums"))
  stopifnot(any(grepl(paste0(id,".sra' is consistent"),messages[[validated]],fixed=TRUE)),
        all(vapply(t$trimmed,function(x)any(grepl(x,messages[[trim]],fixed=TRUE)),TRUE)),
        any(messages[[trim]]==paste("reads passed filter:",qc$after_filtering$total_reads)))
  data.table(run=id,raw=r$read_count,n_ranges=nrow(intervals),selected=t$n,after_pairs=t$after_pairs,
    excluded=t$n-t$after_pairs,selected1=t$selected[1],selected2=t$selected[2],
    filtered1=t$trimmed[1],filtered2=t$trimmed[2],fastp=qc$fastp_version,
    archive_log=validated,trim_log=trim)
}
filtered <- rbindlist(lapply(seq_len(nrow(roster)),function(i) trim_record(roster[i])))
print(filtered[,.(runs=.N,selected=sum(selected),after=sum(after_pairs),excluded=sum(excluded))])
write_precise(filtered,file.path(out,"trim_receipts.tsv"))

# 29v05.3  Recount every mapping state by read block ----
# Runs were split by ordinal position among surviving spots.
# Recover those chunks in source order. Two failed mates count
# as one unmapped pair. A proper nonautosomal pair remains in
# the state frequencies but cannot enter the genomic panel.
audit_run <- function(r) {
  id <- r$run_accession
  info <- receipt(id,"complete")
  parts <- receipt(id,"parts")
  file <- file.path(archive,paste0(id,".parquet"))
  stopifnot(all(vapply(c("stage","condition","rep","label"),function(k) info[[k]]==r[[k]],TRUE)),
     info$source_md5==r$md5,info$run==id,info$reader==reader,info$indices==mask_hash(index_file),
     file.size(file)==info$bytes,mask_hash(file)==info$sha,info$selected==filtered[run==id,selected],
     info$posttrim==filtered[run==id,after_pairs])
  spots <- as.data.table(read_parquet(file))
  intervals <- spans[run==id]
  interval <- findInterval(spots$spot,intervals$start)
  stopifnot(nrow(spots)==info$posttrim,all(diff(spots$spot)>0),all(interval>0L),
     all(spots$spot<=intervals$end[interval]),all(spots$stratum==intervals$stratum[interval]))
  chunks <- list()
  for (ref in mask_labels) {
    piece <- as.data.table(parts[[ref]])
    stopifnot(all(piece$label==ref),all(piece$reader==reader),
         all(piece$reference==indices[reference==ref,unique(index_path)]),
         all(piece$offset==c(0L,head(cumsum(piece$n),-1L))),sum(piece$n)==nrow(spots))
    key <- paste0(ref,"_")
    z <- spots[,startsWith(names(spots),key),with=FALSE]
    setnames(z,substring(names(z),nchar(key)+1L))
    left <- pmin(z$first,z$second)
    end <- pmax(z$first+z$len1,z$second+z$len2)
    auto <- z$ch %in% 1:19
    proper <- z$state==3L
    stopifnot(all(proper==(z$ch>0L)),all(proper==(end>left)),all(z$ch<=23L),
      all(end[auto]<=bounds[z$ch[auto]]),all(z$state %in% 0:3),all(z$forward %in% 0:1))
    for (i in seq_len(nrow(piece))) {
      row <- piece[i]
      observed <- mapping_counts(z[row$offset+seq_len(row$n)])
      expected <- unlist(row[,names(observed),with=FALSE])
      if (!all(observed==expected)) {
        print(rbind(observed,expected))
        stop("Review ",id," ",ref," at offset ",row$offset)
      }
      chunks[[length(chunks)+1L]] <- cbind(data.table(run=id,reference=ref,
           offset=row$offset,n=row$n,threads=row$threads,reported_tlen_disagree=row$tlen_disagree),
           as.data.table(as.list(observed)))
    }
    totals <- mapping_counts(z)
    for (field in names(totals)) stopifnot(totals[[field]]==info[[paste0(key,field)]])
  }
  cat(id,nrow(spots),"paired outcomes checked\n")
  list(summary=as.data.table(info),chunks=rbindlist(chunks))
}
reports <- lapply(seq_len(nrow(roster)),function(i) audit_run(roster[i]))
chunks <- rbindlist(lapply(reports,"[[","chunks"))
full <- rbindlist(lapply(reports,"[[","summary"))
print(full[,.(profiles=.N,n=sum(posttrim),lab=sum(hard_high),full=sum(full_high)),by=.(stage,condition)])
write_precise(full,file.path(out,"mapping_receipts.tsv"))
write_precise(chunks,file.path(out,"mapping_chunks.tsv"))
cat("Saved all",nrow(chunks),"checked mapping blocks in",out,"\n")
