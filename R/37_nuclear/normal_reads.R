# 37_nuclear/normal_reads.R
# Independent single-end H3K27ac processing and strand diagnostics.
source("shared/formats.R")
source("shared/intervals.R")

# Optional upstream step when the exact FASTQs are available. Bowtie 2
# performs alignment. R decodes the CIGAR, verifies primary single-end
# reads and discards the non-autosomal records after counting them.
align_normal_chip <- function(row, fastq, index, directory) {
    stopifnot(file.size(fastq) == row$fastq_bytes, unname(tools::md5sum(fastq)) == row$fastq_md5)
    bam <- file.path(tempdir(), paste0(row$run_accession, ".bam"))
    bowtie <- Sys.which("bowtie2")
    samtools <- Sys.which("samtools")
    args <- c("--end-to-end", "--sensitive", "--seed", "311", "--phred33", "-p", "3", "-x", index, "-U", fastq)
    pipeline <- paste(shQuote(bowtie), paste(shQuote(args), collapse = " "), "|",
                      shQuote(samtools), "view -b -o", shQuote(bam), "-")
    cat(pipeline, "\n")
    stopifnot(nzchar(bowtie), nzchar(samtools), system2("bash", c("-o", "pipefail", "-c", shQuote(pipeline))) == 0L,
              system2(samtools, c("quickcheck", shQuote(bam))) == 0L)
    input <- Rsamtools::BamFile(bam, yieldSize = 250000L)
    limits <- Rsamtools::scanBamHeader(input)[[1L]]$targets
    chromosomes <- paste0("chr", 1:19)
    stopifnot(all(chromosomes %in% names(limits)))
    open(input)
    on.exit(close(input))
    param <- Rsamtools::ScanBamParam(what = c("rname", "flag", "pos", "seq", "cigar", "mapq"))
    total <- bases <- mapped <- 0
    parts <- list()
    repeat {
        reads <- Rsamtools::scanBam(input, param = param)[[1L]]
        if (!length(reads$flag)) break
        stopifnot(all(bitwAnd(reads$flag, 1L + 256L + 2048L) == 0L))
        total <- total + length(reads$flag)
        bases <- bases + sum(BiocGenerics::width(reads$seq))
        placed <- bitwAnd(reads$flag, 4L) == 0L
        mapped <- mapped + sum(placed)
        chr <- as.character(reads$rname[placed])
        start <- reads$pos[placed] - 1L
        span <- GenomicAlignments::cigarWidthAlongReferenceSpace(reads$cigar[placed])
        stopifnot(all(start >= 0 & start + span <= limits[chr]))
        piece <- data.table(start, span, ch = match(chr, chromosomes), mapq = reads$mapq[placed],
                            reverse = as.integer(bitwAnd(reads$flag[placed], 16L) != 0L))
        parts[[length(parts) + 1L]] <- piece[!is.na(ch)]
    }
    stopifnot(total == row$read_count, bases == row$base_count)
    x <- rbindlist(parts)
    stopifnot(all(x$span >= 1L & x$span <= 65535L))
    setorder(x, ch, start, reverse, mapq)
    path <- file.path(directory, paste0(row$run_accession, ".rds"))
    saveRDS(x, path)
    list(path = path, mapped = mapped, autosomal = nrow(x), mapq30 = sum(x$mapq >= 30L))
}

# Keep the first high-quality read per genomic 5' position and strand.
# The reverse-strand 5' coordinate is the final aligned base.
read_endpoints <- function(reads, size) {
    reverse <- reads$reverse == 1L
    position <- reads$start + ifelse(reverse, reads$span - 1L, 0L)
    usable <- which(reads$mapq >= 30L)
    key <- position + size * reverse
    distinct <- logical(nrow(reads))
    distinct[usable] <- !duplicated(key[usable])
    stopifnot(all(position >= 0L & position < size))
    data.table(position, reverse, step = ifelse(reverse, -1L, 1L), high_quality = reads$mapq >= 30L, distinct)
}

# Draw forward ends without replacement and count every reverse end from
# 500 bp upstream through 500 bp downstream. No pair identity is inferred.
strand_spacing <- function(forward, reverse, rng) {
    reverse <- sort(reverse)
    n <- as.integer(min(40000L, length(forward)))
    index <- as.integer(array_from_file(rng$choice(as.integer(length(forward)), n, replace = FALSE))) + 1L
    center <- forward[index]
    bounds <- site_bounds(reverse, center - 500L, center + 501L)
    related <- rep(bounds$left, bounds$n) + sequence(bounds$n)
    distance <- reverse[related] - rep(center, bounds$n)
    stopifnot(all(abs(distance) <= 500))
    list(n = n, histogram = tabulate(distance + 501L, nbins = 1001L), index = index - 1L)
}
