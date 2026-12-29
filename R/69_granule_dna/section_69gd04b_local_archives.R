# 69_granule_dna/section_69gd04b_local_archives.R
# Can reads before selection be recovered for every spot of a lane?
# Unit    One inclusive raw range from a complete normalized local SRA.
# Inputs  69gd01–02, 04a, 69b, 69gd03 probes, optional BAP1_GRANULE_ARCHIVES.
# Outputs 69_granule_dna/recovery/archives.tsv and a probe-only chunk check.
#         If supplied, one independent *.ev per range and chromosome.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd04b_local_archives.R

source("69_granule_dna/archive_mapping.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
input <- Sys.getenv("BAP1_GRANULE_ARCHIVES",file.path(work,"downloads/granule_dna"))
out <- Sys.getenv("BAP1_GRANULE_RECOVERY","69_granule_dna/recovery")
tables <- "69_granule_dna/tables"
data.table::setDTthreads(1L)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
runs <- read.delim(file.path(tables,"runs.tsv"))
ranges <- read.delim(file.path(tables,"all_ranges.tsv"))
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")

# 1. Check the archive itself. A matching receipt proves which request
# was recorded. It does not independently verify the archive MD5.
archives <- runs[c("run","stage","channel","spots","archive_bytes","md5")]
archives$file <- paste0(archives$run,".sra")
archives$bytes <- file.size(file.path(input,archives$file))
archives$present <- !is.na(archives$bytes)
print(archives[c("run","stage","channel","spots","present")])
write_precise(archives,file.path(out,"archives.tsv"))
index <- readRDS("69_strand_index/unique40.rds")
genome <- granule_reference(fasta)

# 2. Exercise stream parsing, spot order and binary serialization with
# several unequal chunks from the real probe containing a mate disagreement.
# Repeats require a fresh recovery directory to protect completed blocks.
run <- "SRR38318579"
probe <- file.path(work,"retained/granule_dna/blocks",run,"1/probe.tab")
stream <- file(probe,"rt")
example <- tryCatch(map_granule_range(stream,1L,16384L,file.path(out,"probe",run),
                                       genome,index,chunk=5000L),finally=close(stream))
print(example)

# 3. Decode each full range locally, with the original read and quality
# columns. Supply a fresh destination and sufficient space before a run.
# No archive is fetched. The primary counts below use retained events.
available <- archives[archives$present,]
for (i in seq_len(nrow(available))) {
  sample <- available[i,]
  archive <- file.path(input,sample$file)
  stopifnot(sample$bytes==sample$archive_bytes,tools::md5sum(archive)==sample$md5)
  if (system(decoder_command(archive,"validate"))!=0L) stop("Invalid archive ",sample$run)
  planned <- ranges[ranges$run==sample$run,]
  inventory <- list()
  for (j in seq_len(nrow(planned))) {
    first <- planned$first[j]
    last <- planned$last[j]
    command <- decoder_command(archive,"vdb",first,last)
    dest <- file.path(out,"blocks",sample$run,sprintf("%.0f",first))
    cat(command,"\n")
    stream <- pipe(command,"rt")
    qc <- tryCatch(map_granule_range(stream,first,last,dest,genome,index),
                   finally={status <- close(stream)})
    if (!is.null(status) && status!=0) stop("Decoder error at ",dest)
    files <- list.files(dest,full.names=TRUE)
    inventory[[j]] <- data.frame(run=sample$run,first,last,file=basename(files),bytes=file.size(files),
                                 sha256=vapply(files,block_digest,"",USE.NAMES=FALSE))
    cat(sample$run,first,last,qc$events[1],"mapped events\n")
  }
  write_precise(do.call(rbind,inventory),file.path(out,paste0(sample$run,"_files.tsv")))
}
cat(nrow(available),"complete local archives processed. See",out,"\n")
