# Original source acquisition, first failures, retained sample records and
# release receipts. No network transfer, Git command or file removal.
# Cell labels, all source paths, counters and decoded values must be exact.
library(data.table)
source("29_takei/spatial_inputs.R")
source("verification/chromatin/compare_tables.R")
out <- "29_takei/tables"
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
ref <- "../investigations/polycomb/results"
archive <- function(name) file.path(ref,paste0("takei_",name))
old_table <- function(name) fread(archive(name),check.names=FALSE,na.strings=c("","NA"),integer64="double")
old_parquet <- function(name) read_parquet(file.path(study,paste0(name,".parquet")))
new_rds <- function(name) readRDS(file.path(out,paste0(name,".rds")))
new_table <- function(name) fread(file.path(out,name),check.names=FALSE,na.strings=c("","NA"),integer64="double")
region_key <- c("cell_type","bin_id")

logs <- "../investigations/polycomb/logs"
code <- "../investigations/polycomb/code"
for (label in c("tree","sources","mrna_source")) {
  name <- paste0(label,".tsv")
  compare_tables(paste0("29t_",label),new_table(name),old_table(name),
                 if (label=="tree") "path" else "file")
}
# The first program expected a recursive commit lookup to return its
# nested tree SHA. Reproduce the failure and the checks in 29t00 separately.
commit <- jsonlite::read_json(file.path(study,"commit.json"))
listing <- jsonlite::read_json(file.path(study,"tree.json"))
root <- jsonlite::read_json(file.path(study,"root.json"))
first <- tryCatch({stopifnot(commit$commit$tree$sha==listing$sha); "passed"},error=conditionMessage)
cat("First assertion",first,"\n")
stopifnot(first!="passed",commit$sha==listing$sha,root$sha==commit$commit$tree$sha,
          identical(listing$tree,root$tree))
old_failure <- readLines(file.path(logs,"takei_index.log"))
stopifnot(any(grepl("403 Client Error",old_failure)))
cat("Initial HTTP error preserved in takei_index.log. No remote request repeated.\n")

deposits <- new_table("deposits.tsv")
fields <- new_table("fields.tsv")
for (label in c("rep1","rep2","readme")) {
  q <- deposits[name==label]
  path <- archive(paste0(label,".json"))
  note <- jsonlite::read_json(path)
  stopifnot(q$md5==note$md5,note$md5==note$expected_md5,note$url==q$url,note$file==q$file)
  if (label=="readme") {
    readme <- file.path(study,note$file)
    stopifnot(file.size(readme)==note$bytes,tools::md5sum(readme)==note$md5,sha256(readme)==note$sha256)
    next
  }
  r <- as.integer(sub("rep","",label))
  group <- fields[rep==r]
  release <- jsonlite::read_json(archive(paste0("release_",label,".json")))
  record <- jsonlite::read_json(file.path(study,paste0("replicate_",r,".json")))
  stopifnot(note$bytes==q$bytes,nchar(note$sha256)==64L,
            !q$present,release$removed,identical(note,release$source),
            release$verified_spots==sum(group$rows),nrow(group)==r+2L,
            sha256(release$stored)==record$sha,identical(record,release$fields),
            record$settings$code==sha256(file.path(code,"takei_rebuild.py")))
  for (file in group$file) {
    proof <- file.path(study,"spots",sub("parquet$","json",file))
    info <- jsonlite::read_json(proof)
    i <- match(file,group$file)
    stopifnot(sha256(proof)==record$settings$inputs[[file]],info$sha==group$sha[i],
              info$code==sha256(file.path(code,"takei_spots.py")),info$source==sha256(path),
              info$rows==group$rows[i],info$n==info$kept+info$unassigned+info$doublet,
              length(info$missing_cells)==0L)
  }
  for (pair in release$combined) stopifnot(sha256(pair[[1L]])==pair[[2L]])
  cat(r,"verified field receipts",nrow(group),"retained spots",sum(group$rows),
      "reported source rows",sum(group$raw_rows_reported),"archive absent\n")
}
for (row in seq_len(nrow(old_table("retained.tsv")))) {
  source <- old_table("retained.tsv")[row]
  stopifnot(sha256(source$path)==source$sha,file.size(source$path)==source$bytes)
}

# Recover the six complete pre-selection records in the two probe logs.
# The field files have a row group per original Arrow batch.
before <- new_rds("raw_examples")
frames <- lapply(1:2,function(r) {
  x <- read_parquet(file.path(study,"spots",paste0("rep",r,"_field0.parquet")),row_groups=0L)
  x[1:3,]
})
compare_tables("29t_raw_examples",before,rbindlist(frames),c(identity_fields,"locus_index"))
# The first pilot reported counts for two consecutive blocks and no
# removals. Demonstrate the same counts from their retained singlets.
pilot <- readLines(file.path(logs,"takei_spot_test.log"))
records <- grep("^pilot ",pilot,value=TRUE)
stopifnot(length(records)==2L)
for (i in seq_along(records)) {
  d <- read_parquet(file.path(study,"spots/rep1_field0.parquet"),row_groups=i-1L)
  printed <- gsub("np.int64[(]([0-9]+)[)]","\\1",records[i])
  counts <- jsonlite::fromJSON(gsub("'",'"',sub(" missing .*","",sub("^pilot ","",printed)),fixed=TRUE))
  stopifnot(counts$n==nrow(d),counts$kept==nrow(d),counts$unassigned==0L,counts$doublet==0L,
            counts$absent_bin==sum(d$bin_number<0L),
            counts$typed==sum(as.character(d$leiden) %in% names(cell_types)),
            all(colSums(is.na(d))==0L))
  observed <- table(d$leiden)
  for (k in names(observed))
    stopifnot(grepl(paste0(k,": ",observed[[k]]),sub("^.*leiden ","",printed),fixed=TRUE))
  cat("Pilot block",i,"spots",counts$n,"typed",counts$typed,"absent bins",counts$absent_bin,"\n")
}

