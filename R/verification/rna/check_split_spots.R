# Check mate parsing on real adult read bodies with constructed read suffixes.
# This does not verify SRA decoding, since the original early archives are absent.
source("10_rna/split_spots.R")
paths <- paste0("/data2/rs_256/rnaseq/mouse/fastqs/RNAseqLateCtrl1_", 1:2, ".fastq.gz")
read_chunk <- function(path) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  readLines(con, n = 4000)
}
mates <- lapply(paths, read_chunk)
heads <- seq.int(1L, 4000L, 4L)
for (i in 1:2) {
  mates[[i]][heads] <- sub(" .*", "", mates[[i]][heads])
  mates[[i]][heads + 2L] <- "+"
}
stopifnot(identical(mates[[1]][heads], mates[[2]][heads]))
interleaved <- as.vector(rbind(matrix(mates[[1]], nrow = 4), matrix(mates[[2]], nrow = 4)))
h <- seq.int(1L, length(interleaved), 4L)
interleaved[h] <- paste0(interleaved[h], ".", rep(1:2, 1000), " other_fields")
stopifnot(identical(mates, split_paired_records(interleaved)))
corrupt <- interleaved
corrupt[5] <- "@another_spot.2"
stopifnot(inherits(try(split_paired_records(corrupt), silent = TRUE), "try-error"),
          inherits(try(split_paired_records(interleaved[-8000]), silent = TRUE), "try-error"))
cat("Split 1,000 pairs and rejected wrong and partial mates. No original SRA input available.\n")
