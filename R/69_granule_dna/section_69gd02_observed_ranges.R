# 69_granule_dna/section_69gd02_observed_ranges.R
# How much of each lane entered the balanced and full measurements?
# Unit    An inclusive range of paired spot IDs within one lane.
# Inputs  69gd01 manifest, original 155 block receipts and files, reference assets.
# Outputs 69_granule_dna/tables/*ranges.tsv, *counters.tsv, raw_inputs_*.tsv,
#         block_files.tsv.gz and mapper_inputs.tsv.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd02_observed_ranges.R

source("69_granule_dna/read_blocks.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
folder <- file.path(work,"retained/granule_dna/blocks")
out <- "69_granule_dna/tables"
runs_file <- file.path(out,"runs.tsv")
runs <- read.delim(runs_file)
autosomes <- paste0("chr",1:19)
chunk <- 8000000L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Rebuild the original schedule in block order. The pilot covers the
# first block of each lane. The complete analysis includes these blocks.
runs <- runs[order(runs$channel,match(runs$stage,c("P7","P21")),runs$run),]
blocks <- do.call(rbind,lapply(seq.int(1L,max(runs$spots),by=chunk),function(first) {
  eligible <- runs[runs$spots>=first,]
  data.frame(eligible,first,last=pmin(first+chunk-1L,eligible$spots))
}))
stopifnot(!anyDuplicated(blocks[c("run","first")]),all(runs$cycles==151L))
print(head(blocks[c("run","channel","stage","first","last")],10))
for (run in runs$run) {
  lane <- blocks[blocks$run==run,]
  stopifnot(identical(as.numeric(lane$first),c(1,head(lane$last,-1L)+1)),
            tail(lane$last,1L)==runs$spots[runs$run==run])
}
print(read_command(blocks$archive[1],blocks$first[1],blocks$last[1]))

# 2. Detect a changed mapping reference or parser before pooling lanes.
# The R-generated lane manifest must also match every stored input hash.
code <- "../investigations"
sources <- c(file.path(work,"retained/granule_dna/oriented.so"),
             file.path(code,"tet_reference/code",c("full_map.cpp","map40.cpp")),
             file.path(code,"granule_dna/oriented.cpp"),file.path(work,"reference_data/mm10.fa"),
             file.path(work,"retained/tet_reference/unique40.bin"),runs_file,
             file.path(code,"granule_dna/raw.py"))
identities <- setNames(vapply(sources,block_digest,"",USE.NAMES=FALSE),basename(sources))
write_precise(data.frame(file=names(identities),bytes=file.size(sources),sha256=identities),
              file.path(out,"mapper_inputs.tsv"))
first_block <- inspect_block(blocks[1,],folder,identities,autosomes)
print(first_block$counters)
other <- parallel::mclapply(2:nrow(blocks),function(i) {
  inspect_block(blocks[i,],folder,identities,autosomes)
},mc.cores=workers)
inspections <- c(list(first_block),other)
bad <- which(!vapply(inspections,is.list,TRUE))
if (length(bad)) stop(blocks$run[bad[1]]," at ",blocks$first[bad[1]]," ",inspections[[bad[1]]])
collect <- function(key) do.call(rbind,lapply(inspections,"[[",key))
ranges <- collect("ranges")
qc <- collect("counters")
files <- collect("files")
observed <- collect("assay")
write_precise(files,file.path(out,"block_files.tsv.gz"))
write_precise(ranges,file.path(out,"all_ranges.tsv"))
write_precise(qc,file.path(out,"all_counters.tsv"))
write_precise(ranges[ranges$first==1,],file.path(out,"probe_ranges.tsv"))
write_precise(qc[qc$first==1,],file.path(out,"probe_counters.tsv"))

# 3. Put the two sequencing lanes in run order before taking the first
# copy at a CpG. The 3- and 6-block sets use equal prefixes in every lane.
# The six-block option is defined in the code but has no archived output.
assays <- observed[order(observed$run,observed$first),]
for (phase in c("first_three","first_six","all")) {
  limit <- switch(phase,first_three=3L,first_six=6L,all=Inf)
  part <- assays[assays$first<=chunk*limit,]
  if (is.finite(limit)) stopifnot(all(table(part$run)==limit),all(part$pairs==chunk))
  stopifnot(all(table(unique(part[c("run","sample")])$sample)==2L))
  print(aggregate(cbind(pairs,events,overlap,disagree,conflict)~sample+stage+chemical,part,sum))
  write.table(part,file.path(out,paste0("raw_inputs_",phase,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
  cat(sprintf("Saved %s, %d ranges, %.0f paired spots and %.0f events in %s\n",
              phase,nrow(part),sum(part$pairs),sum(part$events),out))
}
