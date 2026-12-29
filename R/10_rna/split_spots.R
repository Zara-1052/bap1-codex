# 10_rna/split_spots.R
# How do we keep mates from one SRA spot together?
# Unit    A pair of biological reads streamed by fastq-dump
# Inputs  A local paired SRA archive, two new destination paths, pair count
# Output  Gzipped mates with the same spot token, dummy '+' quality labels
# From research/R run   Rscript verification/rna/check_split_spots.R
# For a local archive, source this file and use split_spots_to_fastq().

# 1. Decode a chunk ending at a complete pair. Return the separate FASTQ lines
# for each mate. Test the read suffixes before removing them.
split_paired_records <- function(lines, offset = 0) {
  if (length(lines) %% 8L != 0L) stop("Partial pair after ", offset, " complete pairs")
  if (!length(lines)) return(list(character(), character()))
  heads <- seq.int(1L, length(lines), 4L)
  ids <- sub("[[:space:]].*$", "", lines[heads])
  spot <- sub("\\.[^.]+$", "", ids)
  first <- seq.int(1L, length(heads), 2L)
  second <- first + 1L
  valid <- startsWith(spot, "@") & ids == paste0(spot, ".", rep(1:2, length(first))) &
           startsWith(lines[heads + 2L], "+") &
           nchar(lines[heads + 1L], type = "bytes") == nchar(lines[heads + 3L], type = "bytes")
  bad <- which(!valid[first] | !valid[second] | spot[first] != spot[second])
  if (length(bad)) {
    i <- bad[1]
    stop("Invalid mate identities or lengths at pair ", offset + i, "   ",
         ids[first[i]], "   ", ids[second[i]])
  }
  lines[heads] <- spot
  lines[heads + 2L] <- "+"
  mate1 <- rep(c(rep(TRUE, 4L), rep(FALSE, 4L)), length(first))
  list(lines[mate1], lines[!mate1])
}

# 2. Validate the archive, skip technical reads, split interleaved read pairs
# and check the total against the paired spot count in the run manifest.
# This routine requires local inputs. Run it with NCBI_SETTINGS set to an
# isolated scratch file. The return value is the number of complete pairs.
split_spots_to_fastq <- function(archive, paths, expected_pairs,
                                 bin = "/home/ubuntu/miniconda3/envs/te_analysis/bin") {
  stopifnot(file.exists(archive), length(paths) == 2L, !anyDuplicated(paths),
            !any(file.exists(paths)), all(dir.exists(dirname(paths))),
            length(expected_pairs) == 1L, is.finite(expected_pairs), expected_pairs > 0,
            nzchar(Sys.getenv("NCBI_SETTINGS")))
  dump <- file.path(bin, "fastq-dump")
  vdb <- file.path(bin, "vdb-validate")
  pigz <- file.path(bin, "pigz")
  archive <- normalizePath(archive, mustWork = TRUE)
  if (system2(vdb, shQuote(archive)) != 0L) stop("Invalid SRA file ", archive)
  command <- paste(shQuote(dump), "--split-spot --skip-technical --stdout --readids", shQuote(archive))
  cat(command, "\n")
  input <- pipe(command, "rt")
  on.exit(if (isOpen(input)) close(input), add = TRUE)
  output <- lapply(paths, function(path) {
    pipe(paste(shQuote(pigz), "-1 -p 1 -c >", shQuote(path)), "wt")
  })
  on.exit(for (f in output) if (isOpen(f)) close(f), add = TRUE)
  pairs <- 0
  repeat {
    lines <- readLines(input, n = 80000L)
    if (!length(lines)) break
    mates <- split_paired_records(lines, pairs)
    writeLines(mates[[1]], output[[1]], useBytes = TRUE)
    writeLines(mates[[2]], output[[2]], useBytes = TRUE)
    pairs <- pairs + length(lines) / 8L
  }
  # Close the decoder and both compressors before accepting the result.
  on.exit(NULL)
  statuses <- vapply(c(list(input), output), function(con) {
    status <- close(con)
    if (is.null(status)) 0L else as.integer(status)
  }, integer(1))
  if (any(statuses != 0L) || pairs != expected_pairs || any(file.size(paths) == 0)) {
    stop("Check decompression and pair counts   ", pairs, " observed, ", expected_pairs, " expected")
  }
  cat("Converted", pairs, "complete pairs\n")
  invisible(pairs)
}
