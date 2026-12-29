# 69_strand_index/section_69f_paired_probe.R
# Can independent paired-read placement recover each saved genomic event?
# Unit: a spot with two biological reads. The surviving unselected probes
# are from 16 Gu runs used in 54l, not the six Purkinje runs.
# Inputs: 69b index, 04a FASTA, 54e read manifests and archived SRA probes.
# Outputs: 69_strand_index/probes/*.rds and tables/{paired_probes,probe_calls}.tsv
# Working directory: research/R
# Rscript 69_strand_index/section_69f_paired_probe.R

source("69_strand_index/paired_placements.R")
source("shared/precision.R")
source("shared/geo_records.R")
root <- "69_strand_index"
tables <- file.path(root,"tables")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
input <- file.path(work,"retained/sequence/em_ranges")
output <- file.path(root,"probes")
dir.create(output,showWarnings=FALSE)
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")
files <- read.delim("54_tissue/tables/gu_range_inputs.tsv")
manifest <- subset(files,block=="prefix" & file=="raw.probe")
targets <- read.delim("54_tissue/tables/strand_sources_all.tsv")
index <- readRDS(file.path(root,"unique40.rds"))
data.table::setDTthreads(1L)
genome <- lapply(paste0("chr",1:19),function(chr) read_mm10_bytes(fasta,chr))

# 1. Only the opening 1,024 paired records per run survive before
# screening. Interpret block numbers relative to the full original
# eight million pairs, rather than subdividing these short probes.
read_pairs <- function(i) {
  run <- manifest$run[i]
  path <- file.path(input,paste0(run,"_prefix"),"raw.probe")
  stopifnot(file_sha(path)==manifest$sha256[i])
  rows <- decode_spots(readLines(path),cycles=151L,first=1L)
  stopifnot(nrow(rows)==1024L)
  rows
}
example <- read_pairs(1)
print(substr(example$a[1:3],7,70))
print(chartr("ACGT","TGCA",stringi::stri_reverse(substr(example$b[1:3],11,74))))

# 2. The genome match uses the same 64 bases in 76- and 151-base
# libraries. R2 is reverse-complemented. The independent 24-base
# search on the other mate fixes the insert if uniquely supported.
# A missing partner is encoded by zero before the filtering options.
records <- summary <- list()
for (i in seq_len(nrow(manifest))) {
  run <- manifest$run[i]
  reads <- read_pairs(i)
  spots <- unique(targets$spots[targets$run==run])
  stopifnot(length(spots)==1L)
  main <- paired_events(reads,spots,genome,index,threshold=20L)
  # The two additional routes exercise the earlier FASTQ input and
  # the quality rescan logic on these same, real Gu probe records.
  # Both headers and sequences for the short layout are generated here.
  id <- paste0("@",run,".",reads$spot)
  lines <- as.vector(rbind(paste0(id,".1"),substr(reads$a,1,76),"+",substr(reads$qa,1,76),
                           paste0(id,".2"),substr(reads$b,1,76),"+",substr(reads$qb,1,76)))
  short <- decode_spot_fastq(lines,76L,1L,run)
  repeated <- paired_events(short,spots,genome,index,threshold=20L)
  stopifnot(identical(event_bytes(main$events),event_bytes(repeated$events)))
  qc <- paired_events(reads,spots,genome,index,threshold=0L)
  high <- qc$events[qc$events$phred>=20L, ]
  high$phred <- 0L
  stopifnot(identical(event_bytes(main$events),event_bytes(high)))
  saveRDS(qc$events,file.path(output,paste0(run,".rds")))
  records[[run]] <- data.frame(run,main$events,row.names=NULL)
  summary[[run]] <- data.frame(run,main$summary,quality_hits=qc$summary$exact)
  cat(run,nrow(main$events),"Q20 events from",nrow(reads),"pairs\n")
}
events <- do.call(rbind,records)
report <- do.call(rbind,summary)
print(head(events))
print(colSums(report[c("spots","no_N","centered","exact","paired","quality_hits")]))
write_precise(report,file.path(tables,"paired_probes.tsv"))
write_precise(events,file.path(tables,"probe_calls.tsv"))
cat("Saved paired alignments from",nrow(manifest),"unselected probes in",tables,"\n")
