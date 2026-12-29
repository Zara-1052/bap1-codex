# 27_esc/section_27d_spot_sampling.R
# Which paired spots and spike-in reads entered each ChIP measurement?
# Unit: one circular block from each of 16 equal archive strata, with
# mates always selected together. These are technical samples.
# Inputs: 27a run key, retained processing logs, fastp and alignment
# records from the 14 full-index libraries and the two hard-index pilots.
# Outputs: tables/sampling/ selected ranges, raw read evidence,
# adapter metrics and checks on the supplied archive products.
# Working directory: research/R
# Rscript 27_esc/section_27d_spot_sampling.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
source("27_esc/paired_alignments.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archive <- file.path(work,"retained/polycomb/conway")
logs <- "../investigations/polycomb/logs"
roster <- fread("27_esc/tables/sources/conway_libraries.tsv",integer64="double")
out <- "27_esc/tables/sampling"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
strata <- 16L
block_size <- 125000L
seed <- 64863L
source("27_esc/circular_spots.R")

# 27d.1  Recreate the circular sample independently of stored selections ----
# Use the original PCG64 stream for the random start only. IDs are
# one-based. When the block crosses the stratum end, read the wrapped
# tail first so that all requested spots are in archive order.
example <- choose_blocks(roster$run_accession[1L],roster$read_count[1L],seed,strata,block_size)
print(head(example))
claimed <- rbindlist(lapply(seq_len(nrow(roster)),function(i)
   choose_blocks(roster$run_accession[i],roster$read_count[i],seed,strata,block_size)))
selected <- roster[cell %in% c("vec_wt","vec_ko")]
ranges <- claimed[run %in% selected$run_accession]
write_precise(ranges,file.path(out,"conway_ev_ranges.tsv"))
write_precise(claimed[!run %in% selected$run_accession],file.path(out,"unused_plan_ranges.tsv"))

# 27d.2  Match the archive validation and actual trim log to the run ----
# A successful log for a concurrent mapper need not indicate that the
# trimmer completed. Require the exact trimming message and both hashes.
paths <- sort(list.files(logs,pattern="[.]log$",full.names=TRUE),method="radix")
related <- vapply(paths,function(f) {
  command <- readLines(f,n=3L,warn=FALSE)[3L]
  !is.na(command) && grepl("CONWAY_REFERENCE=full",command,fixed=TRUE) &&
       grepl("conway_(align|interleaved)[.]py",command)
},logical(1))
reports <- lapply(paths[related],readLines,warn=FALSE)
names(reports) <- basename(paths[related])
single_line <- function(s,field) {
  hits <- grep(paste0("^",field,": [0-9]+$"),s,value=TRUE)
  if (length(hits)!=1L) stop("Expected one line for ",field)
  as.integer(sub("^.*: ","",hits))
}
adapter <- function(s,mate) {
  pos <- which(s==paste0("Detecting adapter sequence for read",mate,"..."))
  stopifnot(length(pos)==1L)
  next_lines <- s[pos+1:6]
  for (line in next_lines) {
    if (grepl("^[ACGTN]+$",line)) return(line)
    if (identical(line,paste0("No adapter detected for read",mate))) return("none")
  }
  stop("Unrecognized adapter message")
}
telomeric <- function(s) {
  repeats <- strrep(c("TTAGGG","CCCTAA"),nchar(s)%/%6L+2L)
  s!="none" && nchar(s)>=12L && any(grepl(s,repeats,fixed=TRUE))
}
receipts <- trim <- sizes <- channels <- list()
for (i in seq_len(nrow(selected))) {
  r <- selected[i]
  run <- r$run_accession
  folder <- file.path(archive,"full/read_meta")
  file <- file.path(folder,paste0(run,"_trim.json"))
  t <- jsonlite::read_json(file,simplifyVector=TRUE)
  proof <- jsonlite::read_json(file.path(folder,paste0(run,"_complete.json")),simplifyVector=TRUE)
  parts <- jsonlite::read_json(file.path(folder,paste0(run,"_blocks.json")),simplifyVector=TRUE)
  stopifnot(r$md5==t$md5,t$run==run,proof$run==run,t$seed==seed,t$strata==strata,
     proof$selected==t$n,proof$used==t$after_pairs,proof$source_md5==r$md5,
     proof$sample==r$sample_accession,proof$gsm==r$gsm,proof$input==r$input_gsm)
  sample_ranges <- ranges[run==r$run_accession]
  stopifnot(all(t$ranges==as.matrix(sample_ranges[,.(stratum,start,end)])))
  sizes[[i]] <- data.table(run,length=as.integer(names(t$read_lengths_52nt_and_under)),
                       reads=as.integer(unlist(t$read_lengths_52nt_and_under)))
  if (r$step<2L) {
    pilot <- jsonlite::read_json(file.path(archive,"read_meta",paste0(run,"_trim.json")),simplifyVector=TRUE)
    for (field in c("md5","ranges","selected","trimmed","n","after_pairs","bases"))
      stopifnot(identical(t[[field]],pilot[[field]]))
  }
  pattern <- paste0("'",run,".sra' is consistent")
  matches <- names(reports)[vapply(reports,function(s)any(grepl(pattern,s,fixed=TRUE)),TRUE)]
  stopifnot(length(matches)>0L)
  for (record in matches) {
    receipt <- paste(run,r$bytes,r$md5)
    statement <- grep(paste0(run,".sra ",sprintf("%.0f",r$bytes)," ",r$md5),reports[[record]],fixed=TRUE)
    if (length(statement)!=1L) stop("Unmatched archive validation ",receipt)
  }
  candidates <- names(reports)[vapply(reports,function(s)
       any(grepl(paste(run,"trimmed",t$after_pairs),s,fixed=TRUE)) &&
       any(grepl(paste0("/",run,"/selected1.fq"),s,fixed=TRUE)),TRUE)]
  if (!length(candidates)) stop("No final trimming log for ",run)
  log <- reports[[tail(candidates,1L)]]
  stopifnot(all(vapply(t$trimmed,function(hash)any(grepl(hash,log,fixed=TRUE)),TRUE)))
  a <- adapter(log,1L)
  b <- adapter(log,2L)
  short <- single_line(log,"reads failed due to too short")
  n <- single_line(log,"reads with adapter trimmed")
  s <- t$summary
  stopifnot(s$before_filtering$total_reads==2L*t$n,s$after_filtering$total_reads==2L*t$after_pairs,
            single_line(log,"reads passed filter")==2L*t$after_pairs,short==t$filtering$too_short_reads)
  trim[[i]] <- cbind(r[,.(gsm,cell,rep,mark,run_accession,title)],
      data.table(read1=a,read2=b,repeat1=telomeric(a),repeat2=telomeric(b),
        version=s$fastp_version,pairs_selected=t$n,pairs_after=t$after_pairs,
        pairs_lost=t$n-t$after_pairs,fraction_lost=1-t$after_pairs/t$n,reads_short=short,
        reads_adapter=n,fraction_adapter=n/(2*t$n),bases_adapter=single_line(log,"bases trimmed due to adapters"),
        proof_sha=sha_file(file),execution=tail(candidates,1L)))

  # 27d.3  Account for every mapping part and both species ----
  # The two references saw the same trimmed input. A suppressed hit
  # in one reference excludes an otherwise unique hit in the other.
  m <- as.data.table(parts$parts)
  for (organism in c("mouse","fly")) {
    d <- m[species==organism]
    stopifnot(all(d$number>0),all(d$offset==c(0L,head(cumsum(d$number),-1L))),sum(d$number)==proof$used,
              all(d$number==d$mapped+d$suppressed+d$unaligned),all(grepl("^[a-f0-9]{64}$",d$sha)))
    for (field in c("mapped","suppressed","unaligned","disagree_tlen")) {
      stopifnot(sum(d[[field]])==proof[[paste(organism,field,sep="_")]])
    }
  }
  stopifnot(proof$mouse_only==proof$mouse_mapped-proof$both_unique-proof$mouse_unique_fly_suppressed,
     proof$fly_only==proof$fly_mapped-proof$both_unique-proof$fly_unique_mouse_suppressed,
     proof$autosomes==proof$mouse_only-sum(proof$mouse_X,proof$mouse_Y,proof$mouse_mt,proof$mouse_other))
  channels[[i]] <- cbind(run=run,m)
  path <- file.path(archive,"full/aligned",paste0(run,".parquet"))
  rows <- length(read_parquet(path,"ch")$ch)
  hash <- sha_file(path)
  stopifnot(rows==proof$autosomes,hash==proof$sha256)
  receipts[[i]] <- data.table(run,gsm=r$gsm,cell=r$cell,mark=r$mark,rep=r$rep,raw=r$read_count,
     selected=sum(sample_ranges$n),post_trim=t$after_pairs,intervals=nrow(sample_ranges),
     alignments=nrow(m),fly_only=proof$fly_only,paired=TRUE,selected_1=t$selected[1L],selected_2=t$selected[2L],
     trimmed_1=t$trimmed[1L],trimmed_2=t$trimmed[2L],archive_bytes=r$bytes,md5=r$md5,
     validation_log=tail(matches,1L),path,rows,sha256=hash)
}
adapter_checks <- rbindlist(trim)
print(adapter_checks[repeat1==TRUE | repeat2==TRUE,.(gsm,cell,mark,read1,read2,fraction_lost)])
evidence <- rbindlist(receipts)
print(evidence[,.(raw=sum(as.numeric(raw)),pairs_sampled=sum(selected),surviving=sum(post_trim),autosomal=sum(rows))])
write_precise(rbindlist(channels),file.path(out,"alignment_blocks.tsv"))
write_precise(rbindlist(sizes),file.path(out,"selected_read_lengths.tsv"))
write_precise(evidence,file.path(out,"conway_ev_integrity.tsv"))
write_precise(adapter_checks,file.path(out,"conway_ev_trim.tsv"))
cat("Stored archive records verified. No complete raw library was reselected here. Saved",out,"\n")

