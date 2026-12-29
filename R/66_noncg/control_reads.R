# Read only the candidate pairs required by the pUC19 comparison.
# Regenerate the private ATAC candidates in 66p1. For missing FASTQs
# retain the original candidate file as an external laboratory input.
read_candidates <- function(id, evidence, private, supplied) {
    if (evidence$origin == "retained_candidates") {
        path <- file.path(supplied, paste0(id, ".tsv"))
        stopifnot(digest::digest(file = path, algo = "sha256") == evidence$candidate_sha)
        pairs <- fread(path, header = FALSE, select = c(1L,4L,5L), col.names = c("record","read1","read2"))
    } else {
        pairs <- readRDS(file.path(private, paste0(id, ".rds")))
    }
    stopifnot(!anyDuplicated(pairs$record), setequal(pairs$record, evidence$events[offset >= 0L, record]))
    pairs
}
sequence_hash <- function(x) digest::digest(toupper(x), algo = "sha256", serialize = FALSE)
reverse_dna <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
