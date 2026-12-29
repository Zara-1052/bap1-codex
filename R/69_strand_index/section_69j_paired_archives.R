# 69_strand_index/section_69j_paired_archives.R
# Can the same events be recovered from a local normalized SRA archive?
# Unit: a biological read pair in the original spot order.
# Inputs: 69b, c, e, 04a reference and a complete run in BAP1_PC_ARCHIVES.
# Outputs: 69_strand_index/recovery/archives.tsv, and when supplied,
# one directory per run and read policy with *.ev and alignment counts.
# Working directory: research/R
# Rscript 69_strand_index/section_69j_paired_archives.R
# The released archives are absent. See 69f–i and 69k for available data.

suppressPackageStartupMessages(library(dplyr))
source("69_strand_index/local_archives.R")
source("shared/precision.R")
root <- "69_strand_index"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
input <- Sys.getenv("BAP1_PC_ARCHIVES",file.path(work,"scratch/tet_reference"))
out <- Sys.getenv("BAP1_PC_RECOVERY",file.path(root,"recovery"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")
meta <- read.delim(file.path(root,"tables/run_identities.tsv"))
controls <- control_sequences(file.path(work,"downloads/tet_reference"))
data.table::setDTthreads(1L)

# 1. An ENA fragment cannot stand in for a completely decoded SRA
# archive. Before processing a local copy, match its size and hash
# to the release, then run the toolkit's own consistency check.
archives <- meta %>% select(run,mouse,assay,spots,cycles,size,md5) %>%
  mutate(file=paste0(run,".sra"),bytes=file.size(file.path(input,file)),present=!is.na(bytes),
         decoder=ifelse(run=="SRR13665300","fastq","vdb"),rescan=mouse=="TKO")
print(archives[c("run","spots","cycles","present","decoder","rescan")])
write_precise(archives,file.path(out,"archives.tsv"))
available <- filter(archives,present)
if (nrow(available)) {
  index <- readRDS(file.path(root,"unique40.rds"))
  genome <- lapply(paste0("chr",1:19),function(chr) read_mm10_bytes(fasta,chr))
} else cat("No complete local archive. Read placement and rescans cannot run here.\n")

# 2. The TKO BS pilot used split FASTQ from fastq-dump. Its
# decoder check compares both ends of the run to tabular records.
# A separate TKO pass uses every central quality before filtering.
place_library <- function(row,archive,rescan=FALSE) {
  run <- row$run
  mode <- if (rescan) "vdb" else row$decoder
  output <- file.path(out,paste0(run,if (rescan) ".quality" else ".calls"))
  stream <- pipe(decoder_command(archive,mode),"rt")
  on.exit(close(stream))
  batches <- process_spots(stream,run,row$cycles,row$spots,genome,index,controls,output,
                           mode,rescan,wt2=row$mouse=="WT2")
  totals <- batches %>% group_by(mate) %>%
    summarise(across(c(spots,no_N,centered,exact,paired),sum),.groups="drop")
  stopifnot(nrow(totals)==2L,all(totals$spots==row$spots))
  print(totals)
  if (rescan) {
    hits <- readRDS(file.path(output,"controls.rds"))
    tab <- control_blocks(hits,controls$labels,run)
    write_precise(tab,file.path(out,paste0(run,"_spike_blocks.tsv.gz")))
  }
  if (row$mouse=="WT2") {
    hits <- readRDS(file.path(output,"controls.rds"))
    calls <- spike_observations(hits,controls$labels)
    offsets <- hits %>% count(sequence,strand,start,name="reads") %>% mutate(run=run)
    sites <- calls %>% group_by(sequence,strand,offset,state,cg) %>%
          summarise(n=n(),C=sum(C),n_high=sum(high),C_high=sum(C*high),.groups="drop") %>%
          mutate(run=run)
    write_precise(offsets,file.path(out,paste0(run,"_offsets.tsv")))
    write_precise(sites,file.path(out,paste0(run,"_spikes.tsv")))
  }
}

# 3. Process one archive at a time. Set a new output directory
# before repeating a run. No local files are removed between passes.
for (i in seq_len(nrow(available))) {
  row <- available[i, ]
  archive <- file.path(input,row$file)
  stopifnot(row$bytes==row$size,tools::md5sum(archive)==row$md5)
  if (system(decoder_command(archive,"validate"))!=0L) stop("Archive validation failed ",row$run)
  if (row$decoder=="fastq") {
    tests <- decoder_agreement(archive,row$run,row$cycles,row$spots)
    write_precise(tests,file.path(out,"decoder_agreement.tsv"))
  }
  place_library(row,archive)
  if (row$rescan) place_library(row,archive,rescan=TRUE)
}
cat(nrow(available),"complete local archives processed. See",out,"\n")
