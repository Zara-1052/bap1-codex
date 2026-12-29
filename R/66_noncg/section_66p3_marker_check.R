# 66_noncg/section_66p3_marker_check.R
# Do the H3K27ac junction candidates identify a unique genomic neighborhood?
# Unit  one candidate pair with a matching pUC19 boundary and at least 20 flank bases
# Inputs  66p1 private H3K27ac candidates, 66p2 flank hashes, mm10 and archived X03453.1
# Outputs  66_noncg/tables/puc19_marker_check.tsv and marker_word_support.tsv
# Working directory  research/R. Rscript 66_noncg/section_66p3_marker_check.R

suppressPackageStartupMessages({ library(data.table); library(Rsamtools) })
source("66_noncg/control_reads.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
work <- Sys.getenv("WORK", "/data2/codex/work")
private <- Sys.getenv("NONCG_READS", file.path(Sys.getenv("TMPDIR"), "noncg_read_pairs"))
supplied <- Sys.getenv("NONCG_CANDIDATES", file.path(work, "scratch/noncg/hits"))
reference <- file.path(work, "reference_data/mm10.fa")
archive <- file.path(work, "retained/noncg/src/X03453.1.fa")
source_url <- "https://www.ebi.ac.uk/ena/browser/api/fasta/X03453.1"
k <- 21L
flanks <- fread(file.path(out, "puc19_flank_hashes.tsv"))
eligible <- unique(flanks[assay == "H3K27ac" & evoc & length >= 20L, .(sample,pair_num)])
cat(nrow(eligible), "candidate pairs in", uniqueN(eligible$sample), "libraries\n")

# 66p3.1  Test each read and its reverse complement in the same pair --------
# An offset is relative to the start of the oriented read. Keep a compact
# query list in memory so no raw read sequence needs to be exported.
record_words <- function(id) {
    data <- readRDS(file.path(out, "control", paste0(id, ".rds")))
    reads <- read_candidates(id, data, private, supplied)
    select <- eligible[sample == id, pair_num]
    reads <- reads[record %in% select]
    stopifnot(setequal(reads$record, select))
    rbindlist(lapply(seq_len(nrow(reads)), function(i) {
        a <- reads$read1[i]
        b <- reads$read2[i]
        variants <- list(R1 = a, R1_reverse = reverse_dna(a), R2 = b, R2_reverse = reverse_dna(b))
        rbindlist(lapply(variants, function(sequence) {
            if (nchar(sequence) < k) return(NULL)
            start <- 0:(nchar(sequence) - k)
            words <- substring(sequence, start + 1L, start + k)
            data.table(sample = id, pair_num = reads$record[i], offset = start,
                       word = words)[!grepl("N", word, fixed = TRUE)]
        }), idcol = "orientation")
    }))
}
query <- rbindlist(lapply(unique(eligible$sample), record_words))

# 66p3.2  Search the marker and two prior mm10 intervals -------------------
# Convert the two half-open starts for GRanges, retaining their end bases.
regions <- GRanges(c("chr6","chr8"), IRanges(c(64700001L,49600001L), c(64770000L,49900000L)))
windows <- scanFa(reference, regions)
stopifnot(file.exists(archive))
cat(source_url, digest::digest(file = archive, algo = "sha256"), "\n")
sequences <- list(driver = as.character(readDNAStringSet(archive)[[1]]),
                  Atoh1 = as.character(windows[[1]]), chr8 = as.character(windows[[2]]))
found <- rbindlist(lapply(sequences, function(sequence) {
    start <- seq_len(nchar(sequence) - k + 1L)
    words <- substring(sequence, start, start + k - 1L)
    query[word %in% words]
}), idcol = "reference")
# The original offset dictionary kept the final orientation if two words
# matched at the same offset. Record any collisions before deduplication.
key <- c("sample","pair_num","reference","offset")
cat(sum(duplicated(found, by = key)), "repeated historical offset keys\n")
found <- found[!duplicated(found, by = key, fromLast = TRUE)]
observed <- unique(found$word)

# 66p3.3  Count nonoverlapping copies genome-wide on both strands ----------
# A match to a repetitive sequence cannot locate an insertion.
nonoverlap <- function(pattern, sequence) {
    hits <- start(matchPattern(pattern, sequence, fixed = TRUE))
    n <- 0L
    next_base <- 1L
    for (position in hits) if (position >= next_base) {
        n <- n + 1L
        next_base <- position + k
    }
    n
}
copies <- setNames(numeric(length(observed)), observed)
sizes <- fread(paste0(reference,".fai"), header = FALSE)
for (i in seq_len(nrow(sizes))) {
    record <- GRanges(sizes$V1[i], IRanges(1L, sizes$V2[i]))
    sequence <- scanFa(reference, record)[[1]]
    for (word in observed) {
        copies[word] <- copies[word] + nonoverlap(word, sequence) + nonoverlap(reverse_dna(word), sequence)
    }
}
found[, `:=`(n_mm10 = copies[word], digest = vapply(word, sequence_hash, ""))]
summary <- rbindlist(lapply(names(sequences), function(name) {
    x <- found[reference == name]
    data.table(reference = name, n_pairs = nrow(eligible),
               pairs_with_21bp = uniqueN(x, by = c("sample","pair_num")),
               pairs_unique_in_mm10 = uniqueN(x[n_mm10 == 1], by = c("sample","pair_num")))
}))
print(summary)
write_precise(found[, !"word"], file.path(out,"marker_word_support.tsv"))
write_precise(summary, file.path(out,"puc19_marker_check.tsv"))
cat("Saved uniqueness evidence without read sequences in", out, "\n")
