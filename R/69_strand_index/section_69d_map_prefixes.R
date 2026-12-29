# 69_strand_index/section_69d_map_prefixes.R
# How often does a unique converted 40-mer agree over the full internal read?
# Unit: an R1 CG/TG observation, including repeated placements.
# Inputs: 69b unique keys, 69c ENA R1 prefixes and the 04a major reference.
# Outputs: 69_strand_index/prefix/*.rds, tables/{prefix_mapping,prefix_batches}.tsv
# Working directory: research/R
# Rscript 69_strand_index/section_69d_map_prefixes.R

suppressPackageStartupMessages(library(data.table))
source("shared/geo_records.R")
source("shared/precision.R")
source("69_strand_index/read_placements.R")
root <- "69_strand_index"
tables <- file.path(root,"tables")
output <- file.path(root,"prefix")
dir.create(output,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
folder <- file.path(work,"downloads/tet_reference")
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")
prefixes <- read.delim(file.path(tables,"prefixes.tsv"))
sources <- read.delim(file.path(tables,"cpg_words.tsv"))
index <- readRDS(file.path(root,"unique40.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
setDTthreads(1L)
size <- 100000L
spots <- 7000000L
minimum_quality <- 20L
stopifnot(identical(key(index),c("left","right")),spots %% size==0L)

# 1. All four samples use the same FASTA, with no assembly masking.
# Keep whole chromosomes available for testing flanks beyond each seed.
genome <- lapply(seq_len(nrow(sources)),function(i) {
  sequence <- read_mm10_bytes(fasta,sources$chrom[i])
  stopifnot(paste0(openssl::sha256(sequence))==sources$sha256[i])
  sequence
})
cat("Loaded",length(genome),"autosomes and",nrow(index),"unique targets\n")

# 2. Find the centered C or T, retain the actual Phred score before
# thresholding and verify the additional 24 bases of each alignment.
# The strict flag does not use quality. It can identify strict hits
# that would have failed the original Q20 requirement.
place_batch <- function(records) {
  bases <- charToRaw(paste0(records$sequence,collapse=""))
  qualities <- charToRaw(paste0(records$quality,collapse=""))
  hits <- centered_hits(bases,76L,6L,index)
  status <- check_internal(hits,bases,genome,76L,6L)
  at <- (hits$local-1L)*76L+hits$offset+1L
  h <- data.frame(hits,read=records$spot[hits$local]-1L,
                  phred=as.integer(qualities[at])-33L,status)
  stopifnot(all(h$phred>=0L & h$phred<94L),all(h$offset %in% 25:49))
  h$local <- NULL
  h
}

# 3. Deduplication of the initial 40-base matches uses chromosome,
# position, strand and cycle. It precedes the longer match test.
# Count quality-passing repeats separately from the first observation.
map_library <- function(i) {
  run <- prefixes$run[i]
  file <- file.path(folder,paste0(run,".prefix"))
  stopifnot(file_sha(file)==prefixes$sha256[i],file.size(file)==prefixes$prefix_bytes[i])
  stream <- gzfile(file,"rt")
  on.exit(close(stream))
  hits <- diagnostics <- list()
  for (batch in seq_len(spots%/%size)) {
    first <- (batch-1L)*size+1L
    reads <- read_prefix_pairs(stream,run,first,size)
    h <- place_batch(reads)
    h$q20 <- h$phred>=minimum_quality
    hits[[batch]] <- h
    diagnostics[[batch]] <- data.frame(run,first,last=first+size-1L,hits=nrow(h),q20=sum(h$q20),
         strict=sum(h$strict),strict_q20=sum(h$strict & h$q20),incompatible_q20=sum(h$incompatible & h$q20))
    if (batch==1L) {
      print(head(h))
      cat(run,"first 100k reads,",sum(h$q20),"Q20 matches,",
          sum(h$incompatible & h$q20),"with C over T in the converted seed\n")
    }
    if (batch %% 10L==0L) cat(run,"completed",batch*size,"reads\n")
  }
  events <- rbindlist(hits)
  events[,first:=FALSE]
  # Every index row uniquely identifies an oriented autosomal position.
  events[q20==TRUE,first:=!duplicated(index*32+offset-25L)]
  calls <- events[q20==TRUE]
  stopifnot(!is.unsorted(calls$read),all(calls$first==
            !duplicated(calls,by=c("chr","pos","strand","offset"))))
  saveRDS(as.data.frame(events),file.path(output,paste0(run,".rds")))
  list(batches=rbindlist(diagnostics),measure=data.frame(run,spots,hits=nrow(calls),
       reads=uniqueN(calls$read),first=sum(calls$first),C=sum(calls$first & calls$y==1L),
       strict=sum(calls$strict),unthresholded=sum(events$strict)))
}
result <- parallel::mclapply(seq_len(nrow(prefixes)),map_library,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop(prefixes$run[bad[1]]," ",result[[bad[1]]])
totals <- rbindlist(lapply(result,"[[","measure"))
print(totals)
write_precise(totals,file.path(tables,"prefix_mapping.tsv"))
write_precise(rbindlist(lapply(result,"[[","batches")),file.path(tables,"prefix_batches.tsv"))
cat("Saved Q20 and unrestricted observations in",output,"\n")
