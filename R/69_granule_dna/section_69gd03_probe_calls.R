# 69_granule_dna/section_69gd03_probe_calls.R
# Can the surviving raw read pairs independently locate the observed strands?
# Unit    An eligible Q20 cytosine in one of four windows per mate.
# Inputs  69gd02 unselected probes, 69b unique40.rds, 04a major FASTA.
# Outputs 69_granule_dna/probes/*.rds and tables/probe_{alignments,conflicts}.tsv.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd03_probe_calls.R

source("shared/precision.R")
source("69_granule_dna/read_blocks.R")
source("69_granule_dna/paired_windows.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
blocks <- file.path(work,"retained/granule_dna/blocks")
tables <- "69_granule_dna/tables"
output <- "69_granule_dna/probes"
dir.create(output,showWarnings=FALSE)
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")
minimum_quality <- 20L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
files <- read.delim(file.path(tables,"block_files.tsv.gz"))
lanes <- read.delim(file.path(tables,"runs.tsv"))
source_files <- subset(files,file=="probe.tab" & bytes>0)
stopifnot(all(source_files$first==1L),setequal(source_files$run,lanes$run))
index <- readRDS("69_strand_index/unique40.rds")
genome <- granule_reference(fasta)
cat(nrow(index),"unique directional keys across",length(genome),"autosomes\n")

# 1. Recover the first 16,384 spot IDs in each lane. Read 2 is sequenced
# from the opposite end. Follow its first candidate window in both views.
probe_reads <- function(run) {
  row <- source_files[source_files$run==run,]
  path <- file.path(blocks,run,"1","probe.tab")
  stopifnot(nrow(row)==1L,block_digest(path)==row$sha256)
  reads <- decode_spots(readLines(path),cycles=151L,first=1L)
  stopifnot(nrow(reads)==16384L)
  reads
}
reads <- probe_reads(lanes$run[1])
mates <- orient_mates(reads)
print(substr(reads$b[1:3],11L,74L))
print(mates$primary[[2]][1:3])

# 2. A 139-base view gives four 64-base placements spaced by 25 bases.
# The 40-base seed is unique on the major reference. A disagreement
# elsewhere in the window or an ambiguous partner can still remove it.
first_window <- granule_window(mates,1L,0L,genome,index,minimum_quality)
print(head(first_window$mappings))
cat(first_window$centered,"unique R1 centers,",first_window$exact,"longer matches\n")
first <- granule_pairs(reads,genome,index,minimum_quality)
print(first$qc)
print(head(first$calls))
if (length(first$conflict)) print(first$calls[first$calls$spot==first$conflict[1],])

# 3. Preserve contradictory calls separately from surviving events.
# A spot with two agreeing ends can report the same CpG twice. The
# choice between these records is deferred until the technical analysis.
save_probe <- function(run,result) {
  saveRDS(result,file.path(output,paste0(run,".rds")))
  conflicting <- result$calls[result$calls$spot %in% result$conflict,]
  cat(run,nrow(result$events),"events kept,",length(result$conflict),"conflicted spots\n")
  list(qc=data.frame(run,result$qc),rejected=data.frame(run=rep(run,nrow(conflicting)),conflicting))
}
first_saved <- save_probe(lanes$run[1],first)
rest <- parallel::mclapply(lanes$run[-1],function(run) {
  result <- granule_pairs(probe_reads(run),genome,index,minimum_quality)
  save_probe(run,result)
},mc.cores=workers)
bad <- which(!vapply(rest,is.list,TRUE))
if (length(bad)) stop(lanes$run[bad[1]+1L]," ",rest[[bad[1]]])
all_lanes <- c(list(first_saved),rest)
alignments <- do.call(rbind,lapply(all_lanes,"[[","qc"))
excluded <- do.call(rbind,lapply(all_lanes,"[[","rejected"))
write_precise(alignments,file.path(tables,"probe_alignments.tsv"))
write_precise(excluded,file.path(tables,"probe_conflicts.tsv"))
print(colSums(alignments[!duplicated(alignments$run),2:7]))
cat("Saved all probe calls and the reason for removing conflicting spots in",output,"and",tables,"\n")
