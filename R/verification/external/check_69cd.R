# Rscript verification/external/check_69cd.R
# All ordered positions, cycle and read identities, calls, strand,
# duplicate and full-match flags and quality values must match exactly.
source("69_strand_index/prefix_records.R")
source("verification/core/compare.R")
source("shared/precision.R")
old <- "../investigations/tet_reference"
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference")
tables <- "69_strand_index/tables"
data.table::setDTthreads(1L)
runs <- read_tsv(file.path(tables,"prefixes.tsv"))
batch <- read_tsv(file.path(tables,"prefix_batches.tsv"))
checks <- inputs <- list()
for (table in c("prefixes","ncbi_runs")) {
  file <- paste0(table,".tsv")
  checks[[table]] <- compare_tables(file.path(tables,file),file.path(old,"results",file),table,"run")
}
for (run in runs$run) {
  x <- readRDS(file.path("69_strand_index/prefix",paste0(run,".rds")))
  paths <- file.path(cache,paste0(run,c(".calls",".strict",".qual")))
  y <- prefix_records(paths[1])
  stopifnot(file.size(paths[2])==nrow(y))
  y$strict <- readBin(paths[2],integer(),n=nrow(y),size=1L,signed=FALSE)==1L
  quality <- prefix_records(paths[3],quality=TRUE)
  checks[[run]] <- compare_tables(x[x$q20,names(y)],y,paste(run,"Q20"))
  checks[[paste0(run,"q")]] <- compare_tables(x[x$strict,names(quality)],quality,paste(run,"64 bases"))
  # Compare the first 100k printed audit independently. Some reads
  # have a C where the actual reference has a T in the 40-base seed.
  log <- if (run %in% c("SRR13665299","SRR13665300")) "tk_raw.log" else paste0("raw_",substring(run,4),".log")
  lines <- readLines(file.path(old,"logs",log))
  line <- grep(paste0("^",run," first 100k reads verified "),lines,value=TRUE)
  stopifnot(length(line)==1L)
  expected <- as.integer(strsplit(line," ",fixed=TRUE)[[1]][c(6,11)])
  row <- batch[batch$run==run & batch$first==1L, ]
  stopifnot(row$q20==expected[1],row$incompatible_q20==expected[2])
  inputs[[run]] <- data.frame(run,file=basename(paths),bytes=file.size(paths),
           sha256=vapply(paths,function(p) digest::digest(file=p,algo="sha256"),""),
           first_100k=row$q20,first_100k_C_over_T=row$incompatible_q20)
  cat(run,nrow(y),"Q20 and",nrow(quality),"unthresholded strict records checked\n")
}
write_precise(do.call(rbind,inputs),"verification/external/69d_sources.tsv")
save_comparison(do.call(rbind,checks),"verification/external/69cd.tsv")
