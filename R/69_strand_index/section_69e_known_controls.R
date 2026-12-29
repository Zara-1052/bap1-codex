# 69_strand_index/section_69e_known_controls.R
# Do known C, 5mC and 5hmC controls respond equally to a quality threshold?
# Unit: an annotated base on a matched control fragment in a Purkinje R1 library.
# Inputs: CEGX control references and four verified 69c partial first mates.
# Outputs: 69_strand_index/controls/{labels,templates,excluded}.tsv,
# control-level reads, per-run *_spikes.tsv and *_offsets.tsv, probe.tsv
# Working directory: research/R
# Rscript 69_strand_index/section_69e_known_controls.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("69_strand_index/read_placements.R")
source("69_strand_index/spike_sites.R")
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/tet_reference")
output <- "69_strand_index/controls"
dir.create(output,showWarnings=FALSE)
prefixes <- read.delim("69_strand_index/tables/prefixes.tsv")
size <- 100000L
count <- 7000000L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. SQfC is absent from the target keys. Inspect its invalid
# strand labels and mismatches separately from the five controls used.
controls <- control_sequences(folder)
print(controls$templates)
print(filter(controls$excluded,disagrees))
print(head(controls$labels))
for (name in names(controls)) write_precise(controls[[name]],file.path(output,paste0(name,".tsv")))
writeLines(controls$templates$converted,file.path(output,"controls.txt"))

# 2. The original probe used the first 100,000 BS reads of the
# knockout library. Recover it while processing the complete prefixes.
counts <- function(x,run) {
  x %>% group_by(sequence,strand,offset,state,cg) %>%
    summarise(n=n(),C_high=sum(C*high),n_high=sum(high),C=sum(C),.groups="drop") %>%
    mutate(run=run)
}
scan_prefix <- function(run) {
  reader <- gzfile(file.path(folder,paste0(run,".prefix")),"rt")
  on.exit(close(reader))
  all_reads <- lapply(seq(1L,count,by=size),function(first) {
    reads <- read_prefix_pairs(reader,run,first,size)
    spike_matches(reads,controls$templates)
  })
  matches <- bind_rows(all_reads)
  calls <- spike_observations(matches,controls$labels)
  if (run=="SRR13665300") {
    probe <- counts(filter(calls,spot<=100000L),run)
    print(probe %>% group_by(state) %>% summarise(across(c(n,C,n_high,C_high),sum)))
    write_precise(probe,file.path(output,"probe.tsv"))
  }

  # 3. Maintain one denominator for all C/T observations and another
  # after the interval and quality filters. The raw hit counts carry
  # the control identity and observed shift independently of the call.
  sites <- counts(calls,run)
  offsets <- matches %>% count(sequence,strand,start,name="reads") %>% mutate(run=run)
  saveRDS(matches,file.path(output,paste0(run,".rds")))
  write_precise(sites,file.path(output,paste0(run,"_spikes.tsv")))
  write_precise(offsets,file.path(output,paste0(run,"_offsets.tsv")))
  cat(run,nrow(matches),"matched control reads,",nrow(calls),"base calls\n")
  sites %>% group_by(run,state) %>% summarise(across(c(n,C,n_high,C_high),sum),.groups="drop")
}
results <- parallel::mclapply(prefixes$run,scan_prefix,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.data.frame,TRUE))
if (length(bad)) stop(prefixes$run[bad[1]]," ",results[[bad[1]]])
summary <- bind_rows(results)
print(summary)
write_precise(summary,file.path(output,"control_summary.tsv"))
cat("Saved R1 control measurements in",output,"\n")
