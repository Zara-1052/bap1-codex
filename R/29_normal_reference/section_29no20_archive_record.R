# 29_normal_reference/section_29no20_archive_record.R
# Which published libraries supplied the developmental monomethylation reference?
# Unit    one public run, submitted SRA interval or historical alignment attempt
# Inputs  29c09 registration, local metadata and the original acquisition logs
# Outputs archive and spot checks, historical steps and indexed pilot comparisons
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no20_archive_record.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_normal_reference/tables/alignment"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- fread("29_coding/tables/parmar_libraries.tsv",integer64="double")
study <- "../investigations/polycomb"
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/parmar")
step_size <- 3000000L
logs <- file.path(study,"logs")
capture <- function(lines,regex) {
  x <- regmatches(lines,regexec(regex,lines,perl=TRUE))
  x[lengths(x)>0]
}

# 29no20.1  Connect each public run to its validation receipt ----
# Experiment titles contain spreadsheet-style references. The
# registrations instead use the XML aliases and submitted sample IDs.
ena <- fread(file.path(input,"ena.tsv"),integer64="double")
analysis <- fread(file.path(input,"analysis.tsv"))
print(ena[run_accession %in% samples$accession,.(run_accession,sample_accession,experiment_title,read_count)])
cat(nrow(ena),"submitted runs and",nrow(analysis),"analysis records\n")
paths <- file.path(logs,c("parmar_probe.log",paste0("parmar_step_",1:140,".log")))
stopifnot(all(file.exists(paths)))
entries <- lapply(paths,readLines,warn=FALSE)
receipt <- list()
for (i in seq_along(entries)) {
  text <- entries[[i]]
  match <- capture(text,"'(SRR[0-9]+)[.]sra' is consistent")
  for (m in match) {
    values <- capture(text,paste0(m[2L],"[.]sra ([0-9]+) ([a-f0-9]{32})"))
    stopifnot(length(values)==1L)
    receipt[[m[2L]]] <- data.table(run=m[2L],archive_bytes=as.numeric(values[[1L]][2L]),
           md5=values[[1L]][3L],validation_log=basename(paths[i]))
  }
}
valid <- rbindlist(receipt)
print(valid)
idx <- match(samples$accession,valid$run)
stopifnot(!anyNA(idx),all(samples$md5==valid$md5[idx]),all(samples$size==valid$archive_bytes[idx]))
write_precise(valid,file.path(out,"archive_receipts.tsv"))

# 29no20.2  Check the pilot interval endpoints and read lengths ----
# In the SRA every spot is one paired observation. The end is
# included. Two pilot slices share the first two spots after 3M.
records <- grep("^\\[\\('",entries[[1L]],value=TRUE)
tokens <- regmatches(records,gregexpr("@SRR[0-9]+[.]sra[.][12][.][12]', [0-9]+, [0-9]+",records))[[1L]]
layout <- fread(text=paste(gsub("'", "",tokens),collapse="\n"),sep=",",header=FALSE,
                col.names=c("read","length","quality"))
print(layout)
stopifnot(nrow(layout)==4L,all(layout$length==101L & layout$quality==101L))
ranges <- list((step_size-3L):(step_size+2L),(step_size+1L):(step_size+5L))
pilot <- rbindlist(lapply(seq_along(ranges),function(i)
     data.table(slice=i,spot=ranges[[i]],in_both=ranges[[i]] %in% ranges[[3L-i]])))
print(pilot)
write_precise(layout,file.path(out,"first_four_reads.tsv"))
write_precise(pilot,file.path(out,"range_overlap.tsv"))

# 29no20.3  Recover interrupted work without treating it as extra pairs ----
# The first attempt aligned the entire three-million-spot partition
# in one process. Later attempts resumed at recorded trimmed-pair
# offsets. An interrupted attempt contributes no additional depth.
actions <- list()
for (k in 1:140) {
  text <- entries[[k+1L]]
  args <- capture(text,"parmar_align[.]py --threads ([0-9]+)")[[1L]]
  stamp <- capture(text,"^exit ([0-9]+) at")
  part <- capture(text,"next chunk (SRR[0-9]+) ([0-9]+) ([0-9]+) ([0-9]+)")
  pieces <- capture(text,"unit verified (SRR[0-9]+) ([0-9]+) (.*)")
  outcome <- if (!length(stamp)) "incomplete log" else if (stamp[[1]][2]!="0") "failed" else "completed"
  role <- if (length(pieces)) "alignment" else if (any(grepl("part verified",text))) "assembled" else
      if (any(grepl("is consistent",text))) "archive" else if (any(grepl("trim verified",text))) "trim" else
      if (any(grepl("complete \\{",text))) "pack" else if (any(text=="finished")) "summary" else "other"
  actions[[k]] <- data.table(step=k,threads=as.integer(args[2]),outcome,role,
      run=if (length(part)) part[[1]][2] else NA_character_,
      partition=if (length(part)) as.integer(part[[1]][3]) else NA_integer_,
      alignment_units=length(pieces),log=basename(paths[k+1L]))
}
attempts <- rbindlist(actions)
print(attempts[,.N,by=.(threads,outcome,role)])
print(attempts[outcome!="completed"])
write_precise(attempts,file.path(out,"steps.tsv"))
cat("Saved archive identities, pilot checks and attempt history in",out,"\n")
