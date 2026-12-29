# 69_strand_index/section_69g_fragment_endpoints.R
# How many oriented observations remain after endpoint deduplication?
# Unit: one dyad, orientation and mate within the saved chromosome 1 fragment.
# Inputs: original partial WT-independent triple-KO BS event file, 01b sites,
# 69d first mates. Optional full local event source in BAP1_PC_EVENTS.
# Outputs: 69_strand_index/packing/counts.rds, {support,blocks,lengths}.tsv and
# paired_prefix.tsv.gz. The saved event example is not a whole library.
# Working directory: research/R
# Rscript 69_strand_index/section_69g_fragment_endpoints.R

source("69_strand_index/pack_observations.R")
source("shared/measurements.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
run <- "SRR13665300"
chr <- "chr1"
input <- Sys.getenv("BAP1_PC_EVENTS",file.path(work,"scratch/tet_reference/packing_test"))
folder <- Sys.getenv("BAP1_PC_PACK","69_strand_index/packing")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
pos <- read_sites(chr)$pos
events <- decode_events(file.path(input,paste0(run,".calls"),paste0(chr,".ev")))
prefix <- readRDS(file.path("69_strand_index/prefix",paste0(run,".rds")))
print(head(events))

# 1. Confirm that shifting away 15 low bits excludes the measured
# C/T call and read block. Shifting 25 bits also removes the insert.
keys <- c("position","strand","mate","offset")
from_columns <- !duplicated(events[c(keys,"insert")]) & events$insert>0L
stopifnot(identical(from_columns,events$first_pair),identical(!duplicated(events[keys]),events$first_read))
flags <- paired_policies(events)
print(vapply(flags,sum,0L))
repeat_pair <- which(events$insert>0L & !events$first_pair)[1]
if (!is.na(repeat_pair)) {
  pair <- events[repeat_pair, ]
  print(subset(events,position==pair$position & mate==pair$mate & strand==pair$strand &
                      offset==pair$offset & insert==pair$insert))
}

# 2. Count every policy on the same alternating strand layout.
# A missing observation has two zero counts. It becomes an undefined
# percentage only when the downstream calculation tries to divide.
counts <- lapply(flags,function(use) event_counts(events,pos,use))
summary <- do.call(rbind,lapply(names(counts),function(name) {
  a <- counts[[name]]
  data.frame(run,chrom=chr,mode=name,hits=nrow(events),support_counts(a),count_storage(a))
}))
stopifnot(all(counts$r1==counts$r1_first+counts$r1_last))
qc <- summarize_events(events)
print(summary)
print(qc$blocks)
saveRDS(counts,file.path(folder,"counts.rds"))
write_precise(summary,file.path(folder,"support.tsv"))
write_precise(qc$blocks,file.path(folder,"blocks.tsv"))
write_precise(qc$lengths,file.path(folder,"lengths.tsv"))

# 3. Compare strict R1 placements in their raw FASTQ order, including
# those with no confirmed partner. A centered offset of zero is cycle
# 25 of the original 76-base read.
expected <- prefix[prefix$chr==1 & prefix$q20 & prefix$strict, ]
r1 <- events[events$mate==1, ]
stopifnot(nrow(r1)>=nrow(expected))
early <- r1[seq_len(nrow(expected)), ]
stopifnot(all(early$position==expected$pos),all(early$strand==expected$strand),
          all(early$offset==expected$offset-25L),all(early$retained==expected$y))
write_precise(data.frame(read=expected$read,early),file.path(folder,"paired_prefix.tsv.gz"))
cat(nrow(expected),"R1 records linked to observed insert lengths in",folder,"\n")
