# Rscript verification/contacts/check_94q41.R
# Inputs come from independent complete R and redirected native replays
# on the earlier index. The aborted pass did not retain its argument vector.
# Counts and coordinates are exact. Fractions of stored runs use 1e-15 for
# cross-language division and decimal decoding. Float heights agree to two
# double ulps or better after reading their decimal representation.
source("verification/contacts/compare.R")
chapter <- "94_claims/tables/probe"
archive <- "verification/contacts/94q41"
read_probe <- function(name) fread(file.path(chapter,paste0(name,".tsv")), integer64 = "double")
inventory <- read_probe("inventory")
observed <- read_probe("chr19")
version <- Sys.getenv("BAP1_PROBE_COPY", "complete")
stopifnot(grepl("^[[:alnum:]]+$", version))
moved_version <- Sys.getenv("BAP1_PROBE_MOVED", "moved")
stopifnot(grepl("^[[:alnum:]]+$", moved_version))
reference <- rbindlist(lapply(c(version,moved_version),function(run)
    fread(file.path(archive,paste0("probe_",run,".tsv")),integer64="double",na.strings = c("","NA"))))
stopifnot(!anyDuplicated(reference$index),!anyDuplicated(reference$path))
checks <- list()
index <- fread("94_claims/inputs/bw_index.tsv",header=FALSE,integer64="double",
               col.names=c("bytes","stamp","path"))
later <- fread("../reviews/opus_audit/offset_marks/results/bw_inventory.tsv",header=FALSE,
          integer64="double",col.names=c("later_bytes","path"))
# Compare the two 2026 inventories before the relocation and the 24s
# re-inventory afterwards. Independently verify the 12 earlier MD5 values.
moves <- fread("verification/chromatin/24s_moved.tsv",integer64="double")
added <- fread("verification/chromatin/24s_added.tsv",integer64="double")
checks$historical <- check_columns(index[!startsWith(path,"/home/ubuntu/"), .(path,later_bytes=bytes)],later,
        "two historical lists", "path")
now <- copy(later)
now[moves,on=.(path=previous),path:=i.current]
now <- rbind(now,added[,.(path,later_bytes=size)])
index[,original:=path]
index[moves,on=.(path=previous),path:=i.current]
checks$inventory <- check_columns(inventory,merge(index,now,by="path",all=TRUE),
        "relocated inventory", "path", fields=c("original","bytes","stamp","later_bytes"))
with_hash <- moves[nzchar(copy_md5)]
stopifnot(nrow(moves) == 29, nrow(with_hash) == 12, nrow(added) == 36)
checks$copies <- check_columns(with_hash[, .(current, copy_md5=unname(tools::md5sum(current)))],
        with_hash,"historical digests for relocated copies","current","copy_md5")
stopifnot(nrow(inventory[outcome == "test"]) == nrow(observed),
  identical(inventory[outcome == "test",path],observed$path))
observed[, measured := outcome == "measured"]
reference[, measured := outcome == "measured"]
checks$outcomes <- check_columns(observed,reference,"status at every nonempty study file", "index", c("path","measured"))
headers <- c("path","chromosomes","first_three","version","nLevels","nBasesCovered","minVal","maxVal","sumData","sumSquared")
checks$headers <- check_columns(observed, reference, "file metadata and missing fields", "index", headers)
counts <- c("path","intervals","gaps","first","last","chr19_length")
checks$lengths <- check_columns(observed[measured == TRUE],reference[measured == TRUE],
   "chr19 interval boundaries and gaps","index",counts)
checks$values <- check_columns(observed[measured == TRUE],reference[measured == TRUE],
   "chr19 interval fractions","index",c("aligned_start","aligned_end","zeros"),
   tolerance=1e-15)
checks$min <- check_columns(observed[measured == TRUE],reference[measured == TRUE],
   "smallest positive value","index","min_positive",relative=2*.Machine$double.eps)
# Omitted zero or missing scores do not count as positive. 24t is an
# independent test on the chromatin track subset using rtracklayer.
signature <- fread("../reviews/opus_audit/offset_marks/results/signatures.tsv")
translated <- fread("24_offsets/tables/signatures.tsv")
checks$signature <- check_columns(translated, signature, "24t chr19 controls", c("track","layer","path"),
                      c("n_values","v_min"), relative=2*.Machine$double.eps, exact="n_values")
overlap <- merge(signature, observed[measured == TRUE], by="path")
print(overlap[, .N, by=layer])
print(observed[, .N, by=.(outcome,finite_header)])
print(inventory[!first | !subsequent, .N, by=.(first,subsequent,outcome)])
stopifnot(nrow(overlap) > 0)
record <- overlap[, .(path,track,layer,n_values,
       positive_runs = intervals - round(zeros * intervals) - missing,
       minimum_reference = v_min, min_positive)]
write_precise(record, file.path(archive,"signature_overlap.tsv"))
stopifnot(all(record$positive_runs == record$n_values))
checks$overlap <- check_columns(record,record[, .(track,layer,path,min_positive = minimum_reference)],
             "independent minimum on overlapping tracks", c("track","layer","path"),
             relative=2*.Machine$double.eps)
write_comparisons(checks, "94q41.tsv")
