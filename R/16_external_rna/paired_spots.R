# 16_external_rna/paired_spots.R
# Reconstruct matched FASTQ records and per-mate QC for a public paired run.
# Used by section_16b2_local_reads.R if its original archive is available.

# Test all eight lines of each spot. SRA tools can separate read number
# with a dot or a slash. The output keeps the spot token alone for STAR.
split_public_spots <- function(lines,first_spot) {
  if (length(lines) %% 8L != 0L || !length(lines)) stop("Incomplete spot at ",first_spot)
  heads <- seq.int(1L,length(lines),4L)
  id <- sub("[ \t].*","",lines[heads])
  spot <- sub("[./][12]$","",id)
  first <- seq.int(1L,length(heads),2L)
  last <- first+1L
  expected <- first_spot+seq_along(first)-1L
  actual <- suppressWarnings(as.numeric(sub("^.*\\.","",spot[first])))
  valid <- startsWith(id,"@") & startsWith(lines[heads+2L],"+") &
           nchar(lines[heads+1L],type = "bytes") == nchar(lines[heads+3L],type = "bytes")
  bad <- which(!valid[first] | !valid[last] | !grepl("[./]1$",id[first]) | !grepl("[./]2$",id[last]) |
               spot[first] != spot[last] | is.na(actual) | actual != expected)
  if (length(bad)) stop("Bad or out-of-order mate ",id[first[bad[1]]]," ",id[last[bad[1]]])
  lines[heads] <- spot
  lines[heads+2L] <- "+"
  is_first <- rep(c(rep(TRUE,4L),rep(FALSE,4L)),length(first))
  list(lines[is_first],lines[!is_first])
}

# Phred 30 corresponds to ASCII 63 under the offset of 33.
# Track integer numerators and length frequencies until the final division.
mate_quality <- function(lines) {
  starts <- seq.int(1L,length(lines),4L)
  reads <- nchar(lines[starts+1L],type = "bytes")
  scores <- lines[starts+3L]
  if (any(!startsWith(lines[starts],"@") | !startsWith(lines[starts+2L],"+") |
          reads != nchar(scores,type = "bytes"))) stop("Malformed FASTQ record")
  ascii <- as.integer(charToRaw(paste0(scores,collapse = "")))
  if (any(ascii < 33L | ascii > 126L)) stop("Invalid Phred+33 quality byte")
  list(pairs = length(starts),bases = length(ascii),q30_bases = sum(ascii >= 63L),
       lengths = table(reads))
}

# The paired ENA route and the decoded archive share this 10,000-pair test.
first_pairs <- function(paths,n = 10000L) {
  mates <- lapply(paths,function(path) {
    f <- gzfile(path,"rt")
    on.exit(close(f))
    lines <- readLines(f,4L*n)
    stopifnot(length(lines) == 4L*n)
    lines
  })
  name <- function(x,suffix) sub(suffix,"",sub("[ \t].*","",x[seq.int(1L,4L*n,4L)]))
  stopifnot(identical(name(mates[[1]],"/1$"),name(mates[[2]],"/2$")))
  result <- lapply(mates,mate_quality)
  data.frame(mate = 1:2,pairs_checked = n,
    lengths = vapply(result,function(x) paste(names(x$lengths),collapse = ","),character(1)),
    Q30 = vapply(result,function(x) x$q30_bases/x$bases,numeric(1)))
}

# Decode either a full archive with fasterq-dump or consecutive 5M-spot
# ranges with fastq-dump. Sum bases across chunks before dividing. The input
# must already exist locally and match the size and digest in the manifest.
decode_public <- function(row,archive,paths,bin,scratch,decoder = "legacy_chunks") {
  stopifnot(decoder %in% c("legacy_chunks","fasterq"),!any(file.exists(paths)),
            file.size(archive) == row$archive_size,tools::md5sum(archive) == row$archive_md5)
  if (system2(file.path(bin,"vdb-validate"),shQuote(archive)) != 0L) stop("Archive invalid")
  outputs <- lapply(paths,gzfile,open = "wt",compression = 1L)
  on.exit(for (f in outputs) close(f))
  totals <- data.frame(mate = 1:2,pairs = 0,bases = 0,q30 = 0)
  lengths <- list()
  first <- if (decoder == "legacy_chunks") seq(1,row$spots,by = 5000000) else 1
  last <- c(first[-1]-1,row$spots)
  for (i in seq_along(first)) {
    command <- if (decoder == "legacy_chunks") {
      c(file.path(bin,"fastq-dump"),"--split-spot","--skip-technical","--stdout","--readids",
        "--minSpotId",sprintf("%.0f",first[i]),"--maxSpotId",sprintf("%.0f",last[i]),archive)
    } else {
      c(file.path(bin,"fasterq-dump"),archive,"--split-spot","--stdout","--seq-defline","@$ac.$si/$ri",
        "--qual-defline","+","--skip-technical","--threads",2L,"--temp",scratch,
        "--disk-limit","9663676416","--disk-limit-tmp","9663676416")
    }
    cat(paste(command,collapse = " "),"\n")
    input <- pipe(paste(shQuote(command),collapse = " "),"rt")
    repeat {
      lines <- readLines(input,80000L)
      if (!length(lines)) break
      mates <- split_public_spots(lines,totals$pairs[1]+1)
      for (mate in 1:2) {
        qc <- mate_quality(mates[[mate]])
        writeLines(mates[[mate]],outputs[[mate]],useBytes = TRUE)
        totals[mate,2:4] <- totals[mate,2:4]+c(qc$pairs,qc$bases,qc$q30_bases)
        lengths[[length(lengths)+1L]] <- data.frame(mate,bp = as.integer(names(qc$lengths)),n = as.numeric(qc$lengths))
      }
    }
    status <- close(input)
    if ((!is.null(status) && status != 0L) || any(totals$pairs != last[i])) stop("Decoder failed at ",last[i])
  }
  stopifnot(sum(totals$bases) == row$bases)
  totals$Q30 <- totals$q30/totals$bases
  list(qc = totals,lengths = aggregate(n ~ mate + bp,do.call(rbind,lengths),sum))
}
