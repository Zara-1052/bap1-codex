# 29_shipman/section_29sh09_archive_attempts.R
# Which attempts produced the reference-specific mapping rates?
# Unit    one archive, alignment or recovery attempt and its recorded filters
# Inputs  the original ENA, SRA and alternative-index logs
# Outputs retrieval failures, decoder example, actual alignment rates and completed offsets
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh09_archive_attempts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
logs <- "../investigations/polycomb/logs"
files <- list.files(logs,pattern="^(external_read_[0-9]+|archive_(probe|verify|step_[0-9]+)|depletion_(restart|step_[0-9]+))[.]log$")

# 29sh09.1  Understand the difference between a paired spot and two reads ----
# The first three spots appear in an archived decoder probe. The two
# mate headers identify one spot. These examples precede the first
# randomly selected spot. They do not contribute to the IP estimates.
probe <- readLines(file.path(logs,"archive_probe.log"),warn=FALSE)
starts <- grep("^@SRR[0-9]+[.]sra[.][1-3][.][12] ",probe)
ids <- sub(" .*","",probe[starts])
bases <- nchar(probe[starts+1L])
qualities <- nchar(probe[starts+3L])
stat <- grep("SRA_READ_TYPE_BIOLOGICAL",probe,value=TRUE)
stopifnot(length(starts)==6L,all(bases==qualities),all(bases==101L),
     all(startsWith(probe[starts+2L],"+")),length(stat)==3L,all(grepl("SRA_READ_FILTER_PASS",stat)))
header <- data.table(header=ids,spot=rep(1:3,each=2L),mate=rep(1:2,3L),bases,qualities)
print(header)
write_precise(header,file.path(out,"decoder_spots.tsv"))

# 29sh09.2  Identify the last complete operation before a retry ----
# Keep absent exit records explicit. For full-reference alignment the
# first accepted offset has 375,000 pairs even in the sample that
# later switched to 125,000. Never infer the next offset by file count.
capture <- function(pattern,text) {
  result <- regmatches(text,regexpr(pattern,text,perl=TRUE))
  if (length(result)) result[1L] else NA_character_
}
steps <- lapply(files,function(file) {
  raw <- readLines(file.path(logs,file),warn=FALSE)
  done <- grep("^exit [0-9]+ at ",raw,value=TRUE)
  rc <- if (length(done)) as.integer(sub("^exit ([0-9]+).*","\\1",done)) else NA_integer_
  cmd <- grep("/bin/bowtie2 -p ",raw,value=TRUE,fixed=TRUE)
  kind <- if (startsWith(file,"depletion")) "full" else "hard"
  id <- capture("SRR2611538[2-7]",raw)
  step <- if (length(cmd)) "align" else if (any(grepl("verified full reference",raw))) "combine" else
      if (any(grepl("MATCH with both",raw))) "join mates" else
      if (any(grepl("vdb-dump",raw))) "SRA extraction" else
      if (any(grepl("curl --",raw))) "source transfer" else "record completion"
  data.table(log=file,start=raw[1L],status=rc,accession=id,reference=kind,stage=step,
            curl_errors=sum(grepl("^curl: ",raw)),confirmed=length(done)==1L && rc==0L)
})
attempts <- rbindlist(steps)[order(start)]
print(attempts[confirmed==FALSE])
write_precise(attempts,file.path(out,"archive_attempts.tsv"))

# 29sh09.3  Recompute the printed overall alignment rate ----
# The denominator here is mates. Fully unaligned pairs can still
# yield a mate alignment if Bowtie2 searches the two reads separately.
# Only concordant proper pairs can enter the binary endpoint product.
alignments <- attempts[stage=="align" & confirmed==TRUE]
measurements <- list()
for (i in seq_len(nrow(alignments))) {
  row <- alignments[i]
  body <- readLines(file.path(logs,row$log),warn=FALSE)
  command <- grep("/bin/bowtie2 -p ",body,value=TRUE,fixed=TRUE)
  stopifnot(length(command)==1L,grepl("-p 1 --dovetail --phred33 --seed 1",command,fixed=TRUE))
  read_count <- function(pattern) as.numeric(capture("[0-9]+",grep(pattern,body,value=TRUE)))
  total <- read_count("^[0-9]+ reads")
  failed_both <- read_count("^[ ]+[0-9]+ [(].*[)] aligned 0 times$")
  proper <- total-read_count("^[ ]+[0-9]+ [(].*[)] aligned concordantly 0 times$")
  reported <- as.numeric(capture("[0-9]+[.][0-9]+",grep("overall alignment rate",body,value=TRUE)))
  percent <- 100*(1-failed_both/(2*total))
  offset <- if (row$reference=="hard") 0L else as.integer(capture("(?<=-s )[0-9]+",command))
  measurements[[i]] <- cbind(row[,.(log,accession,reference)],offset,total,proper,
       unaligned_mates=failed_both,percent_aligned=percent,printed_percent=reported)
}
rates <- rbindlist(measurements)
stopifnot(all(abs(rates$percent_aligned-rates$printed_percent)<=.0050000001))
print(rates[reference=="hard",.(accession,total,proper,percent_aligned,printed_percent)])
write_precise(rates,file.path(out,"mapped_blocks.tsv"))
cat("Saved",nrow(attempts),"attempts and",nrow(rates),"concluded mappings in",out,"\n")
