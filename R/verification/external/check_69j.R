# Rscript verification/external/check_69j.R
# Full archive receipts are *historical* evidence. Only the 1,024
# unselected Gu spots per library survive for a paired stream replay.
suppressPackageStartupMessages(library(dplyr))
source("69_strand_index/local_archives.R")
source("69_strand_index/strand_events.R")
source("shared/precision.R")
source("shared/geo_records.R")
out <- Sys.getenv("BAP1_STREAM_TEST","verification/external/iterations/69j")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
old <- "../investigations/tet_reference/logs"
meta <- read.delim("69_strand_index/recovery/archives.tsv")
receipts <- list()
for (i in seq_len(nrow(meta))) {
  x <- meta[i, ]
  suffix <- substr(x$run,9,11)
  status <- function(stage) {
    path <- file.path(old,paste0(stage,".log"))
    lines <- readLines(path,warn=FALSE)
    success <- grep("^exit [0-9]+ ",lines,value=TRUE)
    stopifnot(length(success)==1L)
    code <- as.integer(strsplit(success," ")[[1]][2])
    if (grepl("^ncbi_|^rescan_download",stage)) {
      expected <- paste("MD5 verified",x$md5,x$size)
      stopifnot(any(startsWith(lines,expected)))
    }
    if (grepl("^validate",stage)) stopifnot(any(grepl(paste0(x$file,"' is consistent"),lines,fixed=TRUE)))
    data.frame(run=x$run,file=x$file,local=x$present,stage,archived_exit=code,sha256=file_sha(path))
  }
  stages <- paste0(c("ncbi_","validate_","stream_","pack_","check_","qual_","spike_"),suffix)
  if (x$rescan) stages <- c(stages,paste0(c("rescan_download_","rescan_stream_","rescan_pack_"),suffix))
  if (suffix %in% c("297","298","292")) stages[4] <- paste0(stages[4],"_wide")
  if (suffix=="297") stages <- c(stages,"pack_297")
  if (suffix=="300") stages <- c(stages,"decode_300","decoder_match")
  receipts[[i]] <- bind_rows(lapply(stages,status))
}
all <- bind_rows(receipts)
print(filter(all,archived_exit!=0))
stopifnot(setequal(all$stage[all$archived_exit!=0],c("pack_297","decode_300")))
write_precise(all,"verification/external/69j_receipts.tsv")
z <- readLines(file.path(old,"decoder_match.log"))
pair <- grep("^[0-9]+ [0-9]+ \\[",z,value=TRUE)
fields <- do.call(rbind,strsplit(gsub("[^a-z0-9 ]","",pair)," +"))
stopifnot(nrow(fields)==2L,all(fields[,3]==fields[,4]),
          all(as.numeric(fields[,2])-as.numeric(fields[,1])==24999))
write_precise(data.frame(first=fields[,1],last=fields[,2],archived_sha256=fields[,3]),
              "verification/external/69j_decoders.tsv")

work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
files <- read.delim("54_tissue/tables/gu_range_inputs.tsv")
manifest <- subset(files,block=="prefix" & file=="raw.probe")
spots <- read.delim("54_tissue/tables/strand_sources_all.tsv")
index <- readRDS("69_strand_index/unique40.rds")
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")
genome <- lapply(paste0("chr",1:19),function(chr) read_mm10_bytes(fasta,chr))
controls <- control_sequences(file.path(work,"downloads/tet_reference"))
data.table::setDTthreads(1L)
checks <- list()
for (run in manifest$run) {
  path <- file.path(work,"retained/sequence/em_ranges",paste0(run,"_prefix"),"raw.probe")
  stopifnot(file_sha(path)==manifest$sha256[manifest$run==run])
  total <- unique(spots$spots[spots$run==run])
  stopifnot(length(total)==1L,total==8000000L)
  x <- readRDS(file.path("69_strand_index/probes",paste0(run,".rds")))
  for (rescan in c(FALSE,TRUE)) {
    output <- file.path(out,paste0(run,if (rescan) ".quality" else ".calls"))
    con <- file(path,"rt")
    result <- tryCatch(process_spots(con,run,151L,total,genome,index,controls,output,
                         rescan=rescan,chunk=256L,limit=1024L,wt2=TRUE),finally=close(con))
    q <- if (rescan) x else x[x$phred>=20, ]
    if (!rescan) q$phred <- 0L
    stopifnot(sum(result$exact)==nrow(q))
    for (chr in 1:19) {
      b <- file.path(output,paste0("chr",chr,".ev"))
      expected <- event_bytes(q[q$chr==chr, ])
      if (length(expected)) {
        stopifnot(file.size(b)==length(expected),identical(expected,readBin(b,"raw",n=length(expected))))
        if (!rescan) {
          raw <- file.path(work,"retained/sequence/em_genome",run,paste0("chr",chr,".ev"))
          stopifnot(identical(expected,readBin(raw,"raw",n=length(expected))))
        }
      } else stopifnot(!file.exists(b))
    }
    if (!rescan) {
      z <- readRDS(file.path(output,"R1_quality.rds"))
      r1 <- x[x$mate==1, ]
      stopifnot(nrow(z)==nrow(r1),all(z$read+1L==r1$spot),all(z$offset==r1$offset+25L),
              all(z$chr==r1$chr),all(z$pos==r1$position),all(z$y==r1$retained),
              all(z$strand==r1$strand),all(z$phred==r1$phred))
    }
    checks[[paste(run,rescan)]] <- data.frame(run,rescan,pairs=1024L,events=nrow(q),
                                    chromosomes=length(unique(q$chr)),bytes=8*nrow(q))
  }
}
report <- bind_rows(checks)
print(report %>% group_by(rescan) %>% summarise(across(c(events,pairs,bytes),sum)))
write_precise(report,"verification/external/69j.tsv")
