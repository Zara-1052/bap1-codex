# verification/rna/check_69gd02.R
# Rscript verification/rna/check_69gd02.R from research/R in mariner_env
source("shared/precision.R")
source("shared/geo_records.R")
chapter <- "69_granule_dna/tables"
old <- "../investigations/granule_dna/results"
proof <- "verification/rna"
sets <- c("probe_ranges","probe_counters","all_ranges","all_counters","raw_inputs_first_three","raw_inputs_all")
checked <- lapply(sets,function(set) {
  file <- paste0(set,".tsv")
  expected <- file.path(old,file)
  measured <- file.path(chapter,file)
  ref <- read.delim(expected)
  new <- read.delim(measured)
  if (!identical(ref,new)) {
    print(all.equal(ref,new))
    stop(set)
  }
  if (startsWith(set,"raw_inputs")) stopifnot(file_sha(expected)==file_sha(measured))
  data.frame(set,rows=nrow(ref),fields=ncol(ref),all_cells_exact=TRUE,raw_sha256=file_sha(measured))
})
files <- read.delim(file.path(chapter,"block_files.tsv.gz"))
blocks <- read.delim(file.path(chapter,"all_ranges.tsv"))
stopifnot(nrow(files)==22*nrow(blocks),!anyDuplicated(files[c("run","first","file")]))
nevents <- sum(files$bytes[endsWith(files$file,".ev")])/8
stopifnot(sum(blocks$events)==nevents,nevents==644586899,nrow(blocks)==155L,
          sum(blocks$last-blocks$first+1)==1213304075)

# Resolve the two forward/backward producers and record actual coverage
# after one late launch failed at the no-overwrite test, another exited 143.
logs <- function(stem) readLines(paste0("../logs/granule_",stem,".log"))
old_transfer <- logs("tail_part1")
stopifnot(any(grepl("undefined symbol: renameat2",old_transfer,fixed=TRUE)),
          any(grepl("\t143$",readLines("../logs/granule_finish_status.tsv"))))
late <- function(part) {
  lines <- grep("verified block transferred",logs(part),value=TRUE)
  indices <- as.integer(sub("^.* transferred ([0-9]+) .*$","\\1",lines))+1L
  key <- sub("^.*blocks/","",lines)
  stopifnot(identical(key,paste(blocks$run[indices],blocks$first[indices],sep="/")))
  indices
}
new <- function(part) {
  lines <- grep("checked new ",logs(part),value=TRUE)
  key <- sub("^.*checked new (SRR[0-9]+ [0-9]+ [0-9]+) .*$","\\1",lines)
  i <- match(key,paste(blocks$run,blocks$first,blocks$last))
  stopifnot(!anyNA(i))
  i
}
origins <- list(pilot=new("probe_part1"),forward=new("all_part1"),
                late_1=late("finish_part1"),late_2=late("finish_part2"))
stopifnot(setequal(origins$late_1,new("finish_part1")),setequal(origins$late_2,new("finish_part2")),
          identical(sort(unlist(origins,use.names=FALSE)),seq_len(nrow(blocks))))
blocks$producer <- NA_character_
for (name in names(origins)) blocks$producer[origins[[name]]] <- name
rechecked <- grep("checked SRR",logs("all_part1"),value=TRUE)
ids <- match(sub("^.*checked ","",rechecked),paste(blocks$run,blocks$first,blocks$last))
stopifnot(setequal(ids,which(blocks$producer!="forward")),!anyDuplicated(ids))
cat(nrow(blocks),"ranges and",nrow(files),"separate file sizes and checksums agree\n")
print(table(blocks$producer))
write_precise(do.call(rbind,checked),file.path(proof,"69gd02.tsv"))
write_precise(blocks,file.path(proof,"69gd02_origins.tsv"))
