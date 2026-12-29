# Rscript verification/chromatin/check_20_staged_collector.R
# Complete the one-pair fixture in reviews/final/staging_test.py. Keep
# the actual shared hard links, but move each retired path aside in its
# private directory instead of unlinking it. This check concerns no
# biological observation and performs no alignment or read transfer.
library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("59_masking/local_alignment.R")
out <- "verification/chromatin"
scratch <- Sys.getenv("TMPDIR")
if (!nzchar(scratch)) stop("Use a private TMPDIR")
fixture <- tempfile("one_fragment_", tmpdir = scratch)
stopifnot(dir.create(fixture))
mate <- c("0001.trim1.fq.gz", "0001.trim2.fq.gz")
reports <- c("fastp.html", "fastp.json")
files <- c(mate, reports)
log <- readLines("../logs/staging_verified.log")
record <- jsonlite::read_json("../investigations/masking/results/full/implementation.json")
mapper <- file_sha("../investigations/fragments/align.py")
share <- file_sha("../investigations/masking/share_trim.py")
stopifnot(record$engine == mapper, sum(log == paste("mapper", mapper, "sharing", share)) == 2L)
py_json <- reticulate::import("json", convert = FALSE)
pa <- reticulate::import("pyarrow", convert = FALSE)
pq <- reticulate::import("pyarrow.parquet", convert = FALSE)
write_receipt <- function(obj, path) {
  value <- reticulate::py_to_r(py_json$dumps(obj, indent = 2L))
  writeBin(charToRaw(value), path)
}

# Decode the old packed record as a zero-based start, width, chromosome,
# minimum mate quality, read-1 polarity and three unused bytes.
packed <- c(writeBin(3000200L, raw(), size = 4, endian = "little"),
            writeBin(105L, raw(), size = 2, endian = "little"),
            as.raw(c(1L, 36L, 0L, 0L, 0L, 0L)))
fragment <- function(path) {
  bytes <- readBin(path, "raw", 12L)
  stopifnot(length(bytes) == 12L, all(bytes[10:12] == as.raw(0L)))
  data.table(ch = as.integer(bytes[7L]), left = readBin(bytes, "integer", 1L, size = 4, endian = "little"),
             span = readBin(bytes[5:6], "integer", 1L, size = 2, signed = FALSE, endian = "little"),
             mapq = as.integer(bytes[8L]), fwd_r1 = as.integer(bytes[9L]))
}
counts <- list(all_pairs = 1L, proper = 1L, autosomes = 1L, mapq30 = 1L,
               sex_x = 0L, sex_y = 0L, disagree_tlen = 0L)
assembly <- fread("04_reference/tables/sequence.tsv")
collect <- function(where, run = "synthetic") {
  staged <- file.path(where, "shared")
  output <- file.path(where, paste0(run, ".parquet"))
  receipt <- file.path(where, paste0(run, "_complete.json"))
  if (file.exists(receipt)) {
    check <- jsonlite::read_json(receipt)
    stopifnot(file_sha(output) == check$sha256, check$label == "fixture")
    return("restart")
  }
  meta <- jsonlite::read_json(file.path(where, "trim.json"))
  verify_trim(staged, meta)
  path <- file.path(staged, "0001.bin")
  chunk <- jsonlite::read_json(file.path(staged, "0001.json"))
  stopifnot(file_sha(path) == chunk$sha256, chunk$all_pairs == meta$filtered_pairs)
  f <- fragment(path)
  stopifnot(nrow(f) == chunk$autosomes, sum(f$mapq >= 30L) == chunk$mapq30,
            all(f$ch %in% 1:19), all(f$left + f$span <= assembly$length[match(paste0("chr", f$ch), assembly$chrom)]))
  setorder(f, ch, left, span, mapq, fwd_r1)
  types <- list(pa$uint8(), pa$uint32(), pa$uint16(), pa$uint8(), pa$uint8())
  fields <- lapply(seq_along(f), function(i) pa$array(as.list(f[[i]]), type = types[[i]]))
  table <- pa$Table$from_arrays(fields, names = as.list(names(f)))
  pq$write_table(table, output, compression = "zstd",
                 use_dictionary = as.list(c("ch","span","mapq","fwd_r1")))
  readback <- as.data.table(read_parquet(output))
  stopifnot(all(unlist(f) == unlist(readback)), nrow(f) == nrow(readback))
  proof <- c(list(accession = run, label = "fixture", source = meta$route, raw_pairs = 1L),
             counts, list(median_length = median(f$span), bytes = file.size(output),
                          sha256 = file_sha(output), chunks = list(chunk)))
  write_receipt(proof, receipt)
  move <- c(files, "0001.bin")
  stopifnot(all(file.rename(file.path(staged, move), file.path(where, "retired", move))))
  "collected"
}
test_order <- function(source_first) {
  where <- file.path(fixture, as.character(source_first))
  src <- file.path(where, "original")
  staged <- file.path(where, "shared")
  stopifnot(dir.create(src, recursive = TRUE), dir.create(file.path(where, "retired")))
  for (file in files) writeBin(charToRaw(paste("staging test", file)), file.path(src, file))
  meta <- list(run = "synthetic", route = "synthetic", total_pairs = 1L, filtered_pairs = 1L,
               pairs = list("0001"), hashes = setNames(lapply(file.path(src, mate), file_sha), mate))
  write_receipt(meta, file.path(where, "trim.json"))
  for (attempt in 1:2) stage_mates(src, staged, meta)
  for (file in files) {
    ids <- system2("stat", c("-c", "%d:%i", file.path(c(src, staged), file)), stdout = TRUE)
    stopifnot(length(ids) == 2L, ids[1] == ids[2])
  }
  if (source_first) stopifnot(file.rename(src, file.path(where, "completed_original")))
  binary <- file.path(staged, "0001.bin")
  writeBin(packed, binary)
  write_receipt(c(list(chunk = "0001", sha256 = file_sha(binary)), counts), file.path(staged, "0001.json"))
  path <- file.path(staged, mate[1])
  saved <- readBin(path, "raw", file.size(path))
  writeBin(charToRaw("fail if consumed"), path)
  error <- tryCatch(collect(where), error = conditionMessage)
  stopifnot(startsWith(error, "Mate digest differs"), !file.exists(file.path(where, "synthetic_complete.json")))
  writeBin(saved, path)
  first <- collect(where)
  second <- collect(where)
  proof <- jsonlite::read_json(file.path(where, "synthetic_complete.json"))
  if (!source_first) verify_trim(src, meta)
  missing <- sum(!file.exists(file.path(staged, c(files, "0001.bin"))))
  stopifnot(missing == 5L, first == "collected", second == "restart", proof$all_pairs == 1L)
  data.table(source_first, rejected = error, all_pairs = proof$all_pairs, mapq30 = proof$mapq30,
             median_length = proof$median_length, paths_retired = missing, repeated = second,
             trim_sha = file_sha(file.path(where, "trim.json")), parquet_sha = proof$sha256)
}
check <- rbindlist(lapply(c(TRUE, FALSE), test_order))
print(check)
stopifnot(uniqueN(check$parquet_sha) == 1L, uniqueN(check$trim_sha) == 1L,
          sum(log == paste("verified synthetic 2 1", check$trim_sha[1])) == 4L,
          sum(log == "Rejected changed mate") == 2L,
          sum(endsWith(log, "verified previous output synthetic")) == 2L,
          sum(grepl("complete synthetic .*'all_pairs': 1, 'proper': 1, 'autosomes': 1, 'mapq30': 1", log)) == 2L)
fwrite(check, file.path(out, "20_collector_fixture.tsv"), sep = "\t")
cat("Both cleanup orders passed with inactive paths moved aside. No unlink or read acquisition tested.\n")
