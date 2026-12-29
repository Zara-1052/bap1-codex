# 29_raw/section_29u02_adult_templates.R
# Which adult H3K27me3 fragments remain after alignment, and how much can the retained records verify?
# Unit    a submitted pair, Bowtie alignment block, or retained proper autosomal template
# Inputs  29u01 sample roster, retained fastp and Bowtie records, eight mm10 fragment archives and 04 sequence lengths
# Outputs 29_raw/tables/adult_sources/ post-trim measurements, block counters and independent depth summaries
# From research/R in mariner_env run
# Rscript 29_raw/section_29u02_adult_templates.R

library(data.table)
library(jsonlite)
setDTthreads(1L)
source("29_coding/gene_regions.R")
source("shared/formats.R")
out <- "29_raw/tables/adult_sources"
libraries <- fread(file.path(out,"public_me3.tsv"),integer64="double",colClasses=list(character="collection_date"))
study <- "../investigations/polycomb"
records <- file.path(study,"results")
log_folder <- file.path(study,"logs")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
fragments <- file.path(work,"retained/polycomb/fragments")
sizes <- fread("04_reference/tables/sequence.tsv")
lengths <- sizes$length[match(autos,sizes$chrom)]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29u02.1  Distinguish completed blocks from interrupted attempts ----
# The first library was aligned in one process, the next in six
# pieces. The later six were handled one checked piece at a time.
# An interrupted job can report its start without supplying a result.
logs <- c("raw_adult.log","raw_restart.log",paste0("chunk_",1:67,".log"))
log_text <- setNames(lapply(file.path(log_folder,logs),readLines,warn=FALSE),logs)
task <- function(f) {
  lines <- log_text[[f]]
  entry <- grep(" (preparing|aligning|packing) SRR[0-9]+| all eight verified$",lines,value=TRUE)
  stopifnot(length(entry)==1L)
  fields <- strsplit(entry," ",fixed=TRUE)[[1]]
  data.table(log=f,stage=fields[2L],accession=if (fields[2L]=="all") NA_character_ else fields[3L],
       part=if (fields[2L]=="aligning") fields[4L] else NA_character_,completed=any(grepl("^exit 0",lines)))
}
schedule <- rbindlist(lapply(logs[-c(1L,2L)],task))
print(schedule[,.(attempts=.N,completed=sum(completed)),by=stage])
print(schedule[completed==FALSE])
write_precise(schedule,file.path(out,"processing_attempts.tsv"))

# 29u02.2  Read the aligner's own denominators and compare with the pair reader ----
# One concordant placement and several possible concordant placements
# are both counted as proper. Discordant-only records are not.
aligner_counts <- function(lines) {
  count <- function(pattern) as.numeric(sub(" .*","",trimws(grep(pattern,lines,value=TRUE))))
  n <- count("^[0-9]+ reads")
  unique <- count("aligned concordantly exactly 1 time")
  multiple <- count("aligned concordantly >1 times")
  failed <- count("\\) aligned concordantly 0 times")
  stopifnot(length(n)>0L,all(unique+multiple+failed==n))
  data.table(all_pairs=n,proper=unique+multiple)
}
chunk_record <- function(id,log) {
  report <- fromJSON(file.path(records,paste0(id,"_trimmed.json")))
  parts <- fromJSON(file.path(records,paste0(id,"_chunks.json")))
  stopifnot(identical(report$parts,names(parts)),identical(report$summary,log),
            log$after_filtering$total_reads==report$filtering$passed_filter_reads)
  columns <- c("all_pairs","proper","autosomes","mapq30","sex_x","sex_y","disagree_tlen","sha")
  rows <- rbindlist(lapply(parts,function(x) as.data.table(x[columns])),idcol="part")
  for (mate in 1:2) {
    names <- paste0(rows$part,".trim",mate,".fq.gz")
    hashes <- unlist(report$files[names],use.names=FALSE)
    stopifnot(length(hashes)==nrow(rows),all(nchar(hashes)==64L))
    rows[,(paste0("trim_sha",mate)):=hashes]
  }
  if (id==libraries$accession[2L]) {
    counts <- aligner_counts(log_text[["raw_restart.log"]])
  } else {
    files <- schedule[accession==id & completed & stage=="aligning"]
    stopifnot(identical(files$part,rows$part))
    counts <- rbindlist(lapply(files$log,function(f)aligner_counts(log_text[[f]])))
  }
  stopifnot(identical(as.numeric(rows$all_pairs),counts$all_pairs),all(rows$proper==counts$proper))
  rows
}

# 29u02.3  Verify every stored proper autosomal template independently ----
# The final compact archive retains neither unmapped reads nor X
# and Y alignments. Their counts depend on the surviving log and
# chunk records. No raw reads or source BAM are inferred here.
measure_library <- function(i) {
  row <- libraries[i]
  id <- row$accession
  qc <- fromJSON(file.path(records,paste0(id,"_fastp.json")))
  before <- qc$before_filtering
  after <- qc$after_filtering
  stopifnot(before$total_reads==2*row$reads,before$total_bases==row$bases,after$total_reads%%2L==0L)
  if (i==1L) {
    parts <- aligner_counts(log_text[["raw_adult.log"]])
    parts[,part:="whole"]
    # Only this early log lacks a TLEN consistency check.
    line <- grep("accession.*all_pairs.*sex_x",log_text[["raw_adult.log"]],value=TRUE)
    stopifnot(length(line)==1L)
    field <- function(name) as.numeric(sub(paste0(".*'",name,"': ([0-9]+).*"),"\\1",line))
    for (name in c("sex_x","sex_y","autosomes","mapq30")) parts[,(name):=field(name)]
    parts[,disagree_tlen:=NA_integer_]
  } else parts <- chunk_record(id,qc)
  parts[,accession:=id]
  total <- parts[,lapply(.SD,sum),.SDcols=c("all_pairs","proper","autosomes","sex_x","sex_y","mapq30","disagree_tlen")]
  stopifnot(2*total$all_pairs==after$total_reads,total$proper<=total$all_pairs,
      total$autosomes+total$sex_x+total$sex_y<=total$proper)
  path <- file.path(fragments,paste0(id,".parquet"))
  raw <- as.data.table(read_parquet(path))
  stopifnot(identical(names(raw),c("ch","left","span","mapq","fwd_r1")),nrow(raw)==total$autosomes,
     all(raw$ch %in% 1:19),all(raw$span>0L & raw$span<=65535L),min(raw$left)>=0L,
     all(raw$left+raw$span<=lengths[raw$ch]),all(raw$mapq>=0 & raw$mapq<=255),
     all(raw$fwd_r1 %in% 0:1),sum(raw$mapq>=30L)==total$mapq30)
  order <- order(raw$ch,raw$left,raw$span,raw$mapq,raw$fwd_r1,method="radix")
  if (any(order!=seq_len(nrow(raw)))) stop("Unsorted template in ",id," at ",which(order!=seq_along(order))[1L])
  summary <- data.table(accession=id,label=row$label,input_pairs=row$reads,hash=fingerprint(path),bytes=file.size(path),
      all_pairs=total$all_pairs,proper=total$proper,autosomes=nrow(raw),sex_x=total$sex_x,sex_y=total$sex_y,
      mapq30=sum(raw$mapq>=30L),median_span=median(raw$span),disagree_tlen=total$disagree_tlen)
  trimmed <- data.table(accession=id,raw_pairs=before$total_reads/2,kept_pairs=after$total_reads/2,
       input_bases=before$total_bases,kept_bases=after$total_bases,parts=nrow(parts),
       submitted_fastq_present=all(file.exists(file.path(work,"scratch/polycomb/me3",paste0(id,".R",1:2,".fastq.gz")))))
  cat(id,nrow(raw),"retained autosomal pairs\n")
  list(summary=summary,chunks=parts,trim=trimmed)
}
results <- parallel::mclapply(seq_len(nrow(libraries)),measure_library,mc.cores=workers)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(libraries$accession[bad[1]]," ",results[[bad[1]]])
totals <- rbindlist(lapply(results,"[[","summary"))
parts <- rbindlist(lapply(results,"[[","chunks"),fill=TRUE)
trimmed <- rbindlist(lapply(results,"[[","trim"))
print(totals[,.(accession,input_pairs,all_pairs,proper,autosomes,mapq30,median_span)])
print(trimmed)
write_precise(trimmed,file.path(out,"trimmed_pairs.tsv"))
write_precise(parts,file.path(out,"processed_chunks.tsv"))
write_precise(totals,file.path(out,"raw_me3_summary.tsv"))
cat("Saved",sum(totals$autosomes),"verified paired-template records as summaries in",out,"\n")
