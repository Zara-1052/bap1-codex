# 04_reference/section_04a_mm10.R
# Do the two mm10 references expose the same sequence to the aligner?
# Unit: one nucleotide per contig. A CpG needs both bases specified.
# Inputs: BSgenome mm10, the historical lab FASTA and 01b CpG positions.
# Outputs: 04_reference/tables/sequence.tsv and masks/chr*.rds. Also rebuild
# the two large FASTA inputs and their indices in a fresh export directory.
# Working directory: research/R
# Rscript 04_reference/section_04a_mm10.R

suppressPackageStartupMessages(library(BSgenome.Mmusculus.UCSC.mm10))
lab_fa <- Sys.getenv("LAB_MM10", "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
output <- Sys.getenv("BAP1_FASTA_DIR", "04_reference/fasta")
tables <- "04_reference/tables"
masks <- "04_reference/masks"
for (folder in c(tables, masks, output)) dir.create(folder, recursive = TRUE, showWarnings = FALSE)
main_fa <- file.path(output, "major.fa")
extended_fa <- file.path(output, "full.fa")
autosomes <- paste0("chr", 1:19)
main <- c(autosomes, "chrX", "chrY", "chrM")
lab_index <- read.delim(paste0(lab_fa, ".fai"), header = FALSE)
contigs <- lab_index$V1
stopifnot(!anyDuplicated(contigs), length(contigs) == 66L, all(main %in% contigs),
          all(seqlengths(Mmusculus)[contigs] == lab_index$V2))

# 1. The core export uses chromosomes in numeric order. The matching
# reference uses all contigs in the order of the laboratory FASTA.
export_mm10 <- function(chromosomes, path) {
  for (chr in chromosomes) {
    sequence <- DNAStringSet(Mmusculus[[chr]])
    names(sequence) <- chr
    Biostrings::writeXStringSet(sequence, path, append = chr != chromosomes[1])
  }
  Rsamtools::indexFa(path)
  idx <- Rsamtools::scanFaIndex(path)
  stopifnot(identical(as.character(seqnames(idx)), chromosomes),
            all(width(idx) == seqlengths(Mmusculus)[chromosomes]))
  cat("Rebuilt", length(chromosomes), "contigs and index in", basename(path), "\n")
}
export_mm10(main, main_fa)
export_mm10(contigs, extended_fa)

# 2. Compare bases in chunks to limit memory. Any difference other than a
# laboratory N changes the interpretation of the mask and requires review.
# Pack bits in genomic order, reversing within each byte for NumPy's
# most-significant-bit-first representation. Pad the final byte with zeros.
pack_visible <- function(x) {
  extra <- (-length(x)) %% 8L
  padded <- matrix(as.raw(c(x, rep(FALSE, extra))), nrow = 8)
  packBits(as.vector(padded[8:1, , drop = FALSE]), type = "raw")
}
lab <- Rsamtools::FaFile(lab_fa)
full <- Rsamtools::FaFile(extended_fa)
open(lab)
open(full)
compare_contig <- function(chr) {
  n <- unname(seqlengths(Mmusculus)[chr])
  range <- GRanges(chr, IRanges(1L, n))
  old <- charToRaw(as.character(Rsamtools::scanFa(lab, param = range)[[1]]))
  ref <- charToRaw(as.character(Rsamtools::scanFa(full, param = range)[[1]]))
  stopifnot(length(old) == n, length(ref) == n)
  N <- charToRaw("N")
  masked_lab <- masked_full <- extra <- other <- 0
  visible <- vector("list", ceiling(n / 4000000))
  for (i in seq_along(visible)) {
    j <- ((i - 1) * 4000000 + 1):min(i * 4000000, n)
    a <- old[j]
    b <- ref[j]
    known <- a != N
    masked_lab <- masked_lab + sum(!known)
    masked_full <- masked_full + sum(b == N)
    extra <- extra + sum(!known & b != N)
    other <- other + sum(known & a != b)
    if (other) stop("Mismatch outside mask at ", chr, " ", j[which(known & a != b)[1]] - 1L)
    visible[[i]] <- pack_visible(known)
  }
  stopifnot(masked_lab - extra == masked_full)
  # Only positions in the unmasked CpG reference are eligible.
  total_cg <- retained_cg <- NA_integer_
  if (chr %in% autosomes) {
    pos <- readRDS(file.path("01_measurements/sites", paste0(chr, ".rds")))$pos
    total_cg <- length(pos)
    retained_cg <- sum(old[pos + 1L] != N & old[pos + 2L] != N)
    saveRDS(list(length = n, packed = do.call(c, visible)), file.path(masks, paste0(chr, ".rds")))
  }
  cat(chr, extra, "additional N bases and", other, "other differences\n")
  data.frame(chrom = chr, length = n, N_historical = masked_lab,
    additional_N = extra, masked_fraction = extra / n, N_full = masked_full,
    other_mismatch = other, sha_masked = paste0(openssl::sha256(old)),
    sha_full = paste0(openssl::sha256(ref)), total_cg, retained_cg,
    md5_bsgenome = paste0(openssl::md5(ref)))
}
sequence <- do.call(rbind, lapply(contigs, compare_contig))
close(lab)
close(full)
auto <- sequence[sequence$chrom %in% autosomes, ]
print(colSums(auto[c("length", "N_historical", "additional_N", "N_full", "other_mismatch",
                     "total_cg", "retained_cg")]))
cat(sprintf("%.3f%% additional autosomal Ns\n", 100 * sum(auto$additional_N) / sum(auto$length)))
data.table::fwrite(sequence, file.path(tables, "sequence.tsv"), sep = "\t", na = "NA")
cat("Saved contig table and autosomal masks in", tables, "and", masks, "\n")
