# Rscript verification/core/reference.R
source("verification/core/compare.R")
source("shared/formats.R")
root <- Sys.getenv("BAP1_RETAINED", "/data2/codex/work/retained")
exports <- Sys.getenv("BAP1_FASTA_DIR", "04_reference/fasta")
dir <- "04_reference/tables"
ref <- "../investigations/masking/results"
poly <- "../investigations/polycomb/results"
old <- read_tsv(file.path(ref, "sequence.tsv"))
new <- read_tsv(file.path(dir, "sequence.tsv"))
seq_fields <- setdiff(names(old), "packed")
# Only the fraction of bases is noninteger. 1e-14 covers 15-digit text
# precision. All actual bases, lengths and packings are exact checks.
sequence_check <- compare_tables(new[seq_fields], old[seq_fields], "contigs", "chrom", "masked_fraction", 1e-14)
masks <- lapply(paste0("chr", 1:19), function(chr) {
  x <- readRDS(file.path("04_reference/masks", paste0(chr, ".rds")))
  p <- file.path(root, "masking", paste0(chr, ".npy"))
  stopifnot(digest::digest(p, file = TRUE, algo = "sha256") == old$packed[old$chrom == chr])
  y <- as.raw(read_npy(p))
  stopifnot(length(x$packed) == length(y))
  data.frame(chrom = chr, bases = x$length, packed_bytes = length(y), changed = sum(x$packed != y))
})
bit_test <- do.call(rbind, masks)
data.table::fwrite(bit_test, "verification/core/packed.tsv", sep = "\t")
stopifnot(sum(bit_test$changed) == 0)
fresh <- file.path(exports, c("major.fa", "full.fa"))
expected <- read_tsv(file.path(ref, "reference_checks.tsv"))
sha <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  paste0(openssl::sha256(con))
}
fasta_check <- compare_tables(data.frame(bytes = file.size(fresh), sha256 = unname(vapply(fresh, sha, ""))),
                              expected[1:2, c("bytes", "sha256")], "exports")
bam <- compare_tables(file.path(dir, "alignment_sources.tsv"), file.path(ref, "alignment_sources.tsv"),
                      "BAM_headers", c("source", "assay", "bam"))
checks <- rbind(sequence_check, fasta_check, bam)
save_comparison(checks, "verification/core/reference.tsv")

# Compare each index and dictionary by contig. The polycomb study exported
# only major chromosomes for BSgenome, but inspected all lab contigs.
sources <- read_tsv(file.path(dir, "source_files.tsv"))
archive <- read_tsv(file.path(poly, "reference_mask_inputs.tsv"))
files <- read_tsv(file.path(dir, "index_files.tsv"))
old_files <- read_tsv(file.path(ref, "index_files.tsv"))
d <- read_tsv(file.path(dir, "index_sequences.tsv"))
lab <- d[d$index == "lab", ]
full <- d[d$index == "full", ]
lab_reference <- read_tsv(file.path(poly, "reference_mask_by_chrom.tsv"))
census <- data.frame(chrom = lab$chrom, bp = lab$length, inspect_N = lab$Ns, inspect_sha = lab$sha_index,
                     lab_sha = lab$expected, index_matches_lab = lab$match)
stopifnot(all(new$sha_full[match(full$chrom, new$chrom)] == full$sha_index),
          all(new$sha_masked[match(lab$chrom, new$chrom)] == lab$sha_index))
checks <- rbind(
  compare_tables(sources[sources$path %in% archive$path, ], archive, "lab_sources", "path"),
  compare_tables(files, old_files[names(files)], "index_parts", "name"),
  compare_tables(census, lab_reference[names(census)], "lab_index", "chrom"),
  compare_tables(full[c("chrom", "length", "sha_index", "expected", "match")],
                 file.path(ref, "unmasked_index.tsv"), "full_index", "chrom"),
  compare_tables(file.path(dir, "dictionary.tsv"), file.path(ref, "dictionary.tsv"), "dictionary", "chrom"))
save_comparison(checks, "verification/core/indexes.tsv")
