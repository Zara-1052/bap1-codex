# 29_normal_reference/section_29no21_trimming_and_mapping.R
# Did each archived read pair enter exactly one alignment range?
# Unit    one inclusive SRA spot range and one zero-based interval of trimmed pairs
# Inputs  29no20 attempt history, trim receipts and original alignment log records
# Outputs per-range trim accounting, alignment offsets, per-run metrics and pilot boundary tests
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no21_trimming_and_mapping.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_normal_reference/tables/alignment"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- fread("29_coding/tables/parmar_libraries.tsv",integer64="double")
study <- "../investigations/polycomb"
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/parmar")
logs <- file.path(study,"logs")
steps <- fread(file.path(out,"steps.tsv"))
metrics <- c("all_pairs","proper","autosomes","mapq30","sex_x","sex_y","disagree_tlen")
chunk_size <- 3000000L
per_thread <- 750000L

# 29no21.1  Identify the successfully verified mapping ranges ----
# Read the logged metrics of each completed invocation directly.
# An earlier attempt at the same offset contributes no counts.
units <- list()
for (stage_id in steps[alignment_units>0L,step]) {
  row <- steps[step==stage_id]
  text <- readLines(file.path(logs,row$log),warn=FALSE)
  fields <- sub("^.*unit verified SRR[0-9]+ [0-9]+ ","",grep("unit verified",text,value=TRUE))
  stopifnot(length(fields)==1L)
  values <- as.data.table(jsonlite::fromJSON(gsub("'",intToUtf8(34L),fields,fixed=TRUE)))
  stopifnot(values$threads==row$threads,values$number==values$all_pairs,
       values$number<=per_thread*row$threads,values$proper<=values$number,
       values$proper>=values$autosomes,values$autosomes>=values$mapq30)
  units[[as.character(stage_id)]] <- cbind(row[,.(step,run,partition)],values)
}
alignment <- rbindlist(units)
print(head(alignment[,.(run,partition,threads,offset,number,proper,autosomes)]))
write_precise(alignment,file.path(out,"alignment_units.tsv"))

# 29no21.2  Compare planned ranges, read lengths and exact post-trim depths ----
# The final slice ends at the actual spot count. Quality failures
# and very short reads are counted separately in the fastp receipt.
trimmed <- list()
for (i in seq_len(nrow(samples))) {
  sample <- samples[i]
  pieces <- jsonlite::fromJSON(file.path(study,"results",paste0(sample$accession,"_parmar_parts.json")),
                              simplifyVector=FALSE)
  first <- seq.int(1L,sample$reads,by=chunk_size)
  last <- pmin(first+chunk_size-1L,sample$reads)
  stopifnot(length(pieces)==length(first))
  for (j in seq_along(first)) {
    record <- pieces[[j]]
    z <- record$trim
    pre <- z$pre
    post <- z$post
    filter <- z$filtering
    n <- last[j]-first[j]+1L
    stopifnot(record$accession==sample$accession,record$part==j,record$stage==sample$stage,
       all(unlist(z$bounds)==c(first[j],last[j])),pre$total_reads==2*n,pre$total_bases==202*n,
       post$total_reads%%2L==0L,post$total_reads==filter$passed_filter_reads,
       sum(unlist(filter))==pre$total_reads)
    receipts <- alignment[run==sample$accession & partition==j][order(offset)]
    previous <- c(0L,head(cumsum(receipts$number),-1L))
    allowed <- pmin(per_thread*receipts$threads,post$total_reads/2-previous)
    stopifnot(nrow(receipts)>0L,all(receipts$offset==previous),all(receipts$number==allowed),
              sum(receipts$number)==post$total_reads/2)
    trimmed[[paste(i,j)]] <- data.table(run=sample$accession,partition=j,start=first[j],end=last[j],
       spots=n,raw_bases=pre$total_bases,pairs=post$total_reads/2,passed_bases=post$total_bases,
       low_quality=filter$low_quality_reads,too_many_N=filter$too_many_N_reads,
       too_short=filter$too_short_reads,too_long=filter$too_long_reads,duplication=z$duplication$rate,
       trim1=z$hashes[["trim1.fastq.gz"]],trim2=z$hashes[["trim2.fastq.gz"]],parts=nrow(receipts))
  }
}
trims <- rbindlist(trimmed)
print(trims[,.(first=min(start),last=max(end),total=sum(spots),retained=sum(pairs),parts=sum(parts)),by=run])
write_precise(trims,file.path(out,"trimming.tsv"))
summary <- alignment[,lapply(.SD,sum),by=run,.SDcols=metrics]
print(summary)
write_precise(summary,file.path(out,"alignment_metrics.tsv"))

# 29no21.3  Recover the split-versus-whole test from the original log ----
# The original normalized archive and both trimmed mates are absent.
# Its byte-equality result is evidence of the earlier test. Only the
# interval arithmetic can be checked again without those reads.
skip <- readLines(file.path(logs,"parmar_skip.log"),warn=FALSE)
ranges <- grep("offset [0-9]+ number [0-9]+ bowtie2 exit",skip,value=TRUE)
tokens <- regmatches(ranges,regexec("offset ([0-9]+) number ([0-9]+) bowtie2 exit ([0-9]+) reader exit ([0-9]+)",ranges))
pilot <- rbindlist(lapply(tokens,function(x) data.table(offset=as.integer(x[2]),pairs=as.integer(x[3]),
          align_exit=as.integer(x[4]),reader_exit=as.integer(x[5]))))
stopifnot(nrow(pilot)==3L,all(pilot$align_exit==0L & pilot$reader_exit==0L),
       pilot$offset[1]==0L,pilot$offset[2]==pilot$pairs[1],sum(pilot$pairs[1:2])==pilot$pairs[3])
print(pilot)
write_precise(pilot,file.path(out,"pilot_mappings.tsv"))
cat("Saved partition bounds, trim and mapping evidence in",out,"\n")
