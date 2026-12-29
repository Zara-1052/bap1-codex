# verification/rna/check_69gd03.R
# Rscript verification/rna/check_69gd03.R from research/R in mariner_env
source("69_granule_dna/paired_windows.R")
source("shared/precision.R")
chapter <- "69_granule_dna"
old <- "../investigations/granule_dna/results"
original <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/granule_dna/blocks")
proof <- "verification/rna"
replay <- Sys.getenv("GRANULE_REPLAY",file.path(proof,"iterations/granule/probes"))
lanes <- read.delim(file.path(chapter,"tables/runs.tsv"))
qc <- read.delim(file.path(chapter,"tables/probe_alignments.tsv"))
results <- list()
for (run in lanes$run) {
  data <- readRDS(file.path(chapter,"probes",paste0(run,".rds")))
  fields <- names(data$calls)
  path <- file.path(replay,run)
  expected <- read.delim(file.path(path,"crosscheck.tsv"),header=FALSE,col.names=fields)
  values <- data$calls
  stopifnot(nrow(values)==nrow(expected),all(as.matrix(values)==as.matrix(expected)))
  counters <- read.delim(file.path(path,"qc.tsv"))
  new <- qc[qc$run==run,names(counters)]
  stopifnot(all(as.matrix(new)==as.matrix(counters)),all(as.matrix(data$qc)==as.matrix(counters)))
  coords <- unique(expected[c("spot","chr","reverse","left","length")])
  bad <- unique(coords$spot[duplicated(coords$spot)])
  clean <- expected[!expected$spot %in% bad,]
  stopifnot(setequal(data$conflict,bad),all(as.matrix(clean)==as.matrix(data$events)))
  for (chr in 1:19) {
    name <- paste0("chr",chr,".ev")
    target <- file.path(path,name)
    ref <- readBin(target,"raw",n=file.size(target))
    historical <- readBin(file.path(original,run,"1",name),"raw",n=length(ref))
    observed <- pack_granule(data$events[data$events$chr==chr,])
    if (!identical(observed,ref) || !identical(historical,ref)) stop(run," ",name," event bytes differ")
    results[[length(results)+1L]] <- data.frame(run,chr,events=length(ref)/8,bytes=length(ref),
       conflicts=length(bad),proposed=sum(expected$chr==chr),all_coordinates_exact=TRUE,
       counters_exact=TRUE,both_sources_exact=TRUE)
  }
}
detail <- do.call(rbind,results)
print(aggregate(cbind(proposed,events,bytes)~run,detail,sum))
write_precise(detail,file.path(proof,"69gd03.tsv"))
cat(sum(detail$events),"retained observations from",sum(detail$proposed),"paired placements exactly reproduced\n")
