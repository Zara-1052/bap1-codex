# 20_fragments/mate_table.R
# Read primary mates and form one record per proper autosomal template.
# The section calling these functions specifies the inputs and output directory.

compile_bam_reader <- function(mariner, destination = tempdir()) {
  decoder <- file.path(destination, "bam_fields")
  args <- c("-O3", "-std=c++17", "20_fragments/bam_fields.cpp",
            paste0("-I", mariner, "/include"), paste0("-L", mariner, "/lib"),
            paste0("-Wl,-rpath,", mariner, "/lib"), "-lhts", "-o", shQuote(decoder))
  if (system2("g++", args) != 0) stop("htslib reader could not be built")
  decoder
}

# Grouping by query name is a file-ordering operation. For coordinate-sorted
# files use the same fast primary-only collator as in the original recount.
# The ATAC files and Bowtie SAM stream already place mates next to each other.
read_alignments <- function(path, order, samtools, decoder) {
  if (order == "coordinate") {
    prefix <- tempfile(pattern = "collate")
    cmd <- paste(shQuote(samtools), "collate -u -O -f -r 100000 -T", shQuote(prefix),
                 shQuote(path), "|", shQuote(decoder), "-")
  } else {
    cmd <- paste(shQuote(decoder), shQuote(path))
  }
  pipe(paste("bash -o pipefail -c", shQuote(cmd)), open = "rb")
}

# Decode a block of consecutive alignments. The final marker distinguishes
# end of file from truncation. Coordinates here are 0-based and end-exclusive.
alignment_block <- function(stream, n_pairs = 200000L) {
  fields <- readBin(stream, integer(), n = n_pairs * 18L, size = 4L)
  last <- length(fields) %% 18L == 1L && tail(fields, 1L) == -2147483647L
  if (last) fields <- head(fields, -1L)
  if ((!last && !length(fields)) || length(fields) %% 18L != 0L)
    stop("Truncated input or an unmatched final alignment")
  tab <- matrix(fields, ncol = 9L, byrow = TRUE,
                dimnames = list(NULL, c("tid", "mtid", "pos", "mpos", "end", "flag", "q", "tlen", "same_name")))
  list(reads = tab, last = last)
}

# Convert two consecutive records into read 1 and read 2, then into fragments.
# A proper pair may have read 1 on either side. Save its signed-length direction
# so that the archived extra TLEN filter can be replayed independently.
pair_mates <- function(z, chromosome, lengths) {
  even <- seq.int(2L, nrow(z), 2L)
  odd <- even - 1L
  r1 <- odd + as.integer(bitwAnd(z[odd, "flag"], 128L) != 0L)
  r2 <- even - (r1 - odd)
  flags <- z[, "flag"]
  bad_pair <- z[even, "same_name"] == 0L |
    bitwAnd(flags[r1], 64L) == 0L | bitwAnd(flags[r2], 128L) == 0L |
    bitwAnd(bitwOr(flags[r1], flags[r2]), 2304L) != 0L
  if (any(bad_pair)) {
    print(z[c(odd, even)[rep(bad_pair, 2)][1:2], , drop = FALSE])
    stop("Expected consecutive primary mates, one read 1 and one read 2")
  }
  # The proper-pair flag (2) must be present on both mates. Test it explicitly
  # even when read 1 alone would produce the same calls.
  good1 <- bitwAnd(flags[r1], 2L) != 0L
  good2 <- bitwAnd(flags[r2], 2L) != 0L
  stopifnot(all(good1 == good2))
  a <- z[r1[good1 & good2], , drop = FALSE]
  b <- z[r2[good1 & good2], , drop = FALSE]
  bad_map <- a[, "tid"] < 0L | a[, "tid"] != b[, "tid"] |
    a[, "mtid"] != b[, "tid"] | b[, "mtid"] != a[, "tid"] |
    a[, "pos"] != b[, "mpos"] | b[, "pos"] != a[, "mpos"]
  if (any(bad_map)) {
    print(rbind(a[which(bad_map)[1L], ], b[which(bad_map)[1L], ]))
    stop("Inconsistent mate coordinates")
  }
  ch <- chromosome[a[, "tid"] + 1L]
  keep <- ch %in% 1:19
  sex_x <- sum(ch == 20L, na.rm = TRUE)
  sex_y <- sum(ch == 21L, na.rm = TRUE)
  a <- a[keep, , drop = FALSE]
  b <- b[keep, , drop = FALSE]
  ch <- ch[keep]

  # Outer aligned span is a direct measurement. Compare the aligner's TLEN
  # with that measurement before using it for the read-1-only reconstruction.
  left <- pmin(a[, "pos"], b[, "pos"])
  end <- pmax(a[, "end"], b[, "end"])
  span <- end - left
  disagree <- abs(a[, "tlen"]) != span | abs(b[, "tlen"]) != span
  if (any(left < 0L | span < 1L | span > 65535L | end > lengths[ch])) stop("Out-of-bounds pair")
  fragments <- data.table(ch, left, span,
                          mapq = pmin(a[, "q"], b[, "q"]),
                          fwd_r1 = as.integer(bitwAnd(a[, "flag"], 16L) == 0L),
                          q1 = a[, "q"], tlen_pos = as.integer(a[, "tlen"] > 0L))
  totals <- c(all_pairs = length(r1), proper = sum(good1 & good2),
              autosomes = length(span), mapq30 = sum(fragments$mapq >= 30L),
              sex_x = sex_x, sex_y = sex_y, disagree_tlen = sum(disagree))
  list(fragments = fragments, counts = totals)
}

# Run one library in bounded blocks and preserve multiplicity in the output.
# Coordinates are sorted as in the paired-end table. Ties use read-1 polarity.
read_fragment_pairs <- function(path, order, samtools, decoder, mm10) {
  header <- system2(samtools, c("view", "-H", shQuote(path)), stdout = TRUE)
  names_in_header <- sub("^@SQ.*\tSN:([^\t]+).*", "\\1", grep("^@SQ", header, value = TRUE))
  genome <- paste0("chr", c(1:19, "X", "Y"))
  chromosome <- match(names_in_header, genome)
  lengths <- mm10$V2[match(genome, mm10$V1)]
  stopifnot(all(1:21 %in% chromosome), !anyNA(lengths[1:19]))
  stream <- read_alignments(path, order, samtools, decoder)
  on.exit(if (isOpen(stream)) close(stream))
  parts <- list()
  counters <- list()
  repeat {
    current <- alignment_block(stream)
    if (nrow(current$reads)) {
      paired <- pair_mates(current$reads, chromosome, lengths)
      parts[[length(parts) + 1L]] <- paired$fragments
      counters[[length(counters) + 1L]] <- paired$counts
    }
    if (current$last) break
  }
  rc <- close(stream)
  on.exit(NULL)
  if (length(rc) && rc != 0L) stop("Collation failed in ", path)
  fragments <- rbindlist(parts)
  totals <- colSums(do.call(rbind, counters))
  stopifnot(totals["autosomes"] == nrow(fragments), totals["mapq30"] > 0L,
            totals["mapq30"] <= totals["autosomes"], totals["proper"] <= totals["all_pairs"])
  setorder(fragments, ch, left, span, mapq, fwd_r1)
  list(fragments = fragments, counts = totals)
}

# Parquet is a file format only. The rows, order and values are all defined in R.
write_fragment_file <- function(table, path) {
  pa <- reticulate::import("pyarrow", convert = FALSE)
  pq <- reticulate::import("pyarrow.parquet", convert = FALSE)
  columns <- lapply(table, function(v) pa$array(v, type = pa$int32()))
  encoded <- pa$Table$from_arrays(unname(columns), names = as.list(names(table)))
  pq$write_table(encoded, path, compression = "zstd",
                 use_dictionary = as.list(setdiff(names(table), "left")))
  invisible(path)
}
