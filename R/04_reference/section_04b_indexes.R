# 04_reference/section_04b_indexes.R
# Do the actual Bowtie 2 indexes encode the adjacent reference sequences?
# Unit: one named chromosome or noncanonical contig.
# Inputs: two installed mm10 indexes and their FASTAs, plus the UCSC dictionary.
# Outputs: 04_reference/tables/{index_sequences,dictionary,index_files,source_files}.tsv
# Working directory: research/R
# Rscript 04_reference/section_04b_indexes.R

suppressPackageStartupMessages(library(Biostrings))
ref <- Sys.getenv("BAP1_REFERENCE", "/data2/codex/work/reference_data")
inspect <- Sys.getenv("BOWTIE_INSPECT", "/data2/codex/work/environments/mariner_env/bin/bowtie2-inspect")
prefix <- c(lab = Sys.getenv("MM10_INDEX", "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"),
            full = file.path(ref, "mm10_full/mm10"))
tables <- "04_reference/tables"
dir.create(tables, showWarnings = FALSE, recursive = TRUE)
full_dict <- paste0(prefix["full"], ".dict")
lab_fa <- paste0(prefix["lab"], ".fa")
lab_order <- read.delim(paste0(lab_fa, ".fai"), header = FALSE)$V1
main_fa <- file.path(ref, "mm10.fa")
sha_file <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  paste0(openssl::sha256(con))
}
# 1. Preserve the file identities independently of the sequence comparison.
# Version and original creation command are unknown for the downloaded index.
parts <- paste0("mm10.", c("1", "2", "3", "4", "rev.1", "rev.2"), ".bt2")
files <- file.path(dirname(prefix["full"]), c(parts, "mm10.dict", "mm10.manifest.json"))
full_files <- data.frame(name = basename(files), bytes = file.size(files),
    sha256 = vapply(files, sha_file, ""), crc32 = vapply(files, digest::digest, "", file = TRUE, algo = "crc32"))
sources <- c(inspect, lab_fa, main_fa, paste0(c(lab_fa, main_fa), ".fai"),
             sort(Sys.glob(paste0(prefix["lab"], ".*.bt2"))), paste0(prefix["full"], ".fa"))
lab_files <- data.frame(path = sources, bytes = file.size(sources), sha256 = vapply(sources, sha_file, ""))
data.table::fwrite(lab_files, file.path(tables, "source_files.tsv"), sep = "\t")
data.table::fwrite(full_files, file.path(tables, "index_files.tsv"), sep = "\t")

# 2. Extract FASTA from each index in the original line widths. This
# command only decodes the index. The R comparison uses the contig name
# even if the dictionary happens to list chromosomes in a different order.
read_index <- function(name, line_width) {
  fasta <- paste0(prefix[name], ".fa")
  out <- tempfile(pattern = paste0("inspect_", name), fileext = ".fa")
  status <- system2(inspect, c("-a", line_width, shQuote(prefix[name])), stdout = out)
  if (status != 0L) stop("bowtie2-inspect failed for ", name)
  entries <- fasta.index(out, seqtype = "DNA")
  entries$chrom <- sub(" .*", "", entries$desc)
  stopifnot(!anyDuplicated(entries$chrom), setequal(entries$chrom, lab_order))
  ref <- Rsamtools::FaFile(fasta)
  open(ref)
  on.exit(close(ref))
  results <- lapply(seq_len(nrow(entries)), function(i) {
    chr <- entries$chrom[i]
    decoded <- readDNAStringSet(entries[i, ])[[1]]
    segment <- GenomicRanges::GRanges(chr, IRanges::IRanges(1L, length(decoded)))
    expected <- Rsamtools::scanFa(ref, param = segment)[[1]]
    if (!isTRUE(decoded == expected)) stop(name, " differs on ", chr)
    bytes <- charToRaw(as.character(decoded))
    hash <- paste0(openssl::sha256(bytes))
    cat(name, chr, length(decoded), hash, "\n")
    data.frame(index = name, chrom = chr, length = length(decoded),
       Ns = letterFrequency(decoded, "N")[[1]], sha_index = hash,
       expected = paste0(openssl::sha256(charToRaw(as.character(expected)))),
       md5 = paste0(openssl::md5(bytes)), match = hash == paste0(openssl::sha256(charToRaw(as.character(expected)))))
  })
  do.call(rbind, results)
}
historical <- read_index("lab", 4096)
whole <- read_index("full", 8192)
data.table::fwrite(rbind(historical, whole), file.path(tables, "index_sequences.tsv"), sep = "\t")

# 3. A sequence dictionary names an M5 digest for each contig. Compare
# those identifiers one at a time to guard against a silent ordering error.
lines <- grep("^@SQ", readLines(full_dict), value = TRUE)
tag <- function(key) {
  pieces <- strsplit(lines, "\t", fixed = TRUE)
  vapply(pieces, function(fields) {
    hit <- fields[startsWith(fields, paste0(key, ":"))]
    substring(hit, nchar(key) + 2L)
  }, "")
}
chrom <- tag("SN")
j <- match(chrom, whole$chrom)
dictionary <- data.frame(chrom, dictionary_order = seq_along(chrom) - 1L,
   lab_order = match(chrom, lab_order) - 1L, length = as.integer(tag("LN")),
   M5 = tag("M5"), md5_bsgenome = whole$md5[j], match = tag("M5") == whole$md5[j])
stopifnot(nrow(dictionary) == 66, !anyDuplicated(chrom), all(dictionary$match),
          all(dictionary$length == whole$length[j]))
data.table::fwrite(dictionary, file.path(tables, "dictionary.tsv"), sep = "\t")
cat("Saved both index comparisons and dictionary identities in", tables, "\n")
