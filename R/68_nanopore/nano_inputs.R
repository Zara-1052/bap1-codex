# 68_nanopore/nano_inputs.R
# All public inputs are already on the authorized machine. These readers
# never request a download, cloud restore or access to raw archives.
source("shared/precision.R")
nano_downloads <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/nanopore")
nano_tables <- "68_nanopore/tables"
autosomes <- paste0("chr",1:19)
nano_ids <- paste0("GSM",8582102:8582105)
nano_fields <- c("H","M","C","del","fail","diff","nocall")
mouse_ids <- c("CBM2","CBM3")
library_ids <- c("2_1","2_2","3_1","3_2")
hash_input <- function(name,url,md5=NA_character_,folder=nano_downloads) {
  path <- file.path(folder,name)
  if (!file.exists(path)) stop("Missing input ",path)
  received <- unname(tools::md5sum(path))
  if (!is.na(md5) && md5!=received) stop("MD5 mismatch in ",path)
  timestamp <- as.numeric(file.info(path)$mtime)
  time <- format(as.POSIXct(floor(timestamp),origin="1970-01-01",tz="UTC"),"%Y-%m-%dT%H:%M:%S")
  micro <- round((timestamp-floor(timestamp))*1e6)
  utc <- paste0(time,if (micro>0) sprintf(".%06d",as.integer(micro)) else "","+00:00")
  data.frame(name,bytes=file.size(path),sha256=digest::digest(file=path,algo="sha256"),
             md5=received,md5_provided=!is.na(md5),url,modified_utc=utc)
}
# Parse all lines in one retained SOFT record, preserving their order.
soft_values <- function(lines,key) {
  prefix <- paste0("!Sample_",key," = ")
  substring(lines[startsWith(lines,prefix)],nchar(prefix)+1L)
}
read_nano_map <- function(chr) readRDS(file.path("68_nanopore/map",paste0(chr,".rds")))
read_mm39 <- function(chr) readRDS(file.path("68_nanopore/reference",paste0(chr,".rds")))
read_nano_count <- function(chr,sample) {
  path <- file.path("68_nanopore",sample,paste0(chr,".rds"))
  v <- readRDS(path)
  stopifnot(v$sample==sample,identical(v$fields,nano_fields))
  v$counts
}
nano_counts <- function(chr) {
  first <- read_nano_count(chr,nano_ids[1])
  y <- array(0L,c(nrow(first),4,2,7),dimnames=list(NULL,nano_ids,c("plus","minus"),nano_fields))
  y[,1, , ] <- first
  for (j in 2:4) y[,j, , ] <- read_nano_count(chr,nano_ids[j])
  y
}
