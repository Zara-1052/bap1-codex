# 66_noncg/section_66p1_word_scan.R
# Are there exact pUC19 matches in assays without a spike-in?
# Unit  a reference word or a complete read pair
# Inputs  mm10, EM-seq control FASTA, ATAC BAMs and available CUT&RUN reads
# Outputs  66_noncg/tables/control/{sample}.rds and source manifests
# Working directory  research/R. Rscript 66_noncg/section_66p1_word_scan.R
# Set TMPDIR to private scratch before Rscript. Raw reads stay there.

suppressPackageStartupMessages({ library(data.table); library(Biostrings) })
source("shared/precision.R")
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
work <- Sys.getenv("WORK", "/data2/codex/work")
fastq <- Sys.getenv("CUT_FASTQ_DIR", file.path(lab, "fastq"))
atac <- Sys.getenv("ATAC_BAM_DIR", "/data/rs_256/atac_workdir/aligned.aug10")
fasta <- file.path(repos, "mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa")
reference <- file.path(work, "reference_data/mm10.fa")
candidate_cache <- Sys.getenv("NONCG_CANDIDATES", file.path(work, "scratch/noncg/hits"))
# Private decoded reads are intermediate material. 66p2 reads them from
# the same directory. Keep the summary tables and coordinate-only records.
private <- Sys.getenv("NONCG_READS", file.path(Sys.getenv("TMPDIR"), "noncg_read_pairs"))
stopifnot(nzchar(Sys.getenv("TMPDIR")), startsWith(normalizePath(dirname(private)), "/data2/bap1-r/"))
destination <- "66_noncg/tables/control"
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
dir.create(private, recursive = TRUE, mode = "0700", showWarnings = FALSE)
mariner <- Sys.getenv("MARINER", "/data2/codex/work/environments/mariner_env")
k <- 31L
requested <- strsplit(Sys.getenv("NONCG_SCAN_IDS", ""), ",", fixed = TRUE)[[1]]
ac <- c("H3K27acEarlyCtrl1_SRR37101517","H3K27acEarlyCtrl2_SRR37101515",
        "H3K27acEarlyCtrl3_SRR37101514","H3K27acEarlyCtrl4_SRR37101513",
        "H3K27acEarlyMut1_SRR37101512","H3K27acEarlyMut2_SRR37101511",
        "H3K27acEarlyMut3_SRR37101510","H3K27acEarlyMut4_SRR37101509")
ids <- c("mm10", ac, paste0("ATACctrl", 1:6), paste0("ATACmut", 1:6))
if (length(requested)) { stopifnot(all(requested %in% ids)); ids <- requested }

# 66p1.1  Index every 31-base word in both orientations ---------------------
# A match contributes once for every reference location carrying that
# sequence. The reference and all stored offsets are zero-based.
controls <- readDNAStringSet(fasta)
puc <- as.character(controls[["plasmid_puc19c"]])
stopifnot(nchar(puc) == 2686L)
positions <- 0:(nchar(puc) - k)
words <- substring(puc, positions + 1L, positions + k)
dictionary <- rbind(data.table(start = positions, strand = "+", word = words),
                    data.table(start = positions, strand = "-", word = as.character(reverseComplement(DNAStringSet(words)))))
stopifnot(all(nchar(dictionary$word) == k))
query <- file.path(tempdir(), "exact_words.txt")
writeLines(dictionary$word, query)
cat(nrow(dictionary), "oriented words,", uniqueN(dictionary$word), "distinct sequences\n")

# 66p1.2  A compiled reader performs exact string lookup on large files -----
# It reports matches by dictionary row and offset. For a BAM, a negative
# offset describes a word starting before this read. The older prescreen
# inadvertently retained these cross-record windows.
reader <- file.path(tempdir(), "read_words")
lib <- file.path(mariner, "lib")
args <- c("-O3", "-std=c++14", "66_noncg/read_words.cpp", "-o", reader,
          paste0("-I", mariner, "/include"), paste0("-L", lib), paste0("-Wl,-rpath,", lib), "-lhts", "-lz")
cat("g++", paste(args, collapse = " "), "\n")
stopifnot(system2("g++", shQuote(args)) == 0L)
# A length L run of A,C,G,T supports max(0, L-k+1) valid words.
describe <- function(hits, lengths, pairs, layout_name) {
    runs <- lengths[layout == layout_name]
    valid <- runs[, sum(as.numeric(frequency) * pmax(0, as.numeric(length) - k + 1))]
    first <- unique(hits[mate == 1L, record])
    second <- unique(hits[mate == 2L, record])
    summary <- data.table(pairs, valid_words = valid, R1 = length(first), R2 = length(second),
                          both = length(intersect(first, second)), any = length(union(first, second)))
    if (!pairs) summary[, any := nrow(hits)]
    matches <- data.table(start = positions, n_word_matches = tabulate(dictionary$start[hits$query] + 1L, length(positions)))
    list(summary = summary, matches = matches)
}

# 66p1.3  Recompute whole-read matches from the retained sequence of each hit
# This direct substring check is also available when original FASTQs have
# been removed. In that case all-pair counts and missed hits are unknown.
direct_hits <- function(pairs) {
    dictionary_index <- split(seq_len(nrow(dictionary)), dictionary$word)
    parts <- list()
    for (i in seq_len(nrow(pairs))) for (mate_id in 1:2) {
        bases <- pairs[[paste0("read", mate_id)]][i]
        if (nchar(bases) < k) next
        offsets <- 0:(nchar(bases) - k)
        observed <- substring(bases, offsets + 1L, offsets + k)
        index <- dictionary_index[observed]
        number <- lengths(index)
        if (!sum(number)) next
        parts[[length(parts) + 1L]] <- data.table(record = pairs$record[i], mate = mate_id,
                    offset = rep(offsets, number), query = unlist(index, use.names = FALSE))
    }
    rbindlist(parts)
}
# Record only the coordinates of matched query words in the returned
# project. Candidate sequences remain in the original private location
# or the private re-extraction folder for the next section.
for (id in ids) {
    if (id == "mm10") {
        format <- "fasta"
        paths <- reference
    } else if (id %in% ac) {
        format <- "fastq"
        paths <- file.path(fastq, paste0(id, "_R", 1:2, "_001.fastq.gz"))
    } else {
        format <- "bam"
        paths <- Sys.glob(file.path(atac, "251126_ATAC_adult*", paste0(id, "_aligned_reads.bam")))
        stopifnot(length(paths) == 1L)
    }
    prefix <- file.path(private, id)
    cat(id, format, paste(paths, collapse = ", "), "\n")
    source <- data.table(sample = id, format = format, path = paths, available = file.exists(paths),
                         bytes = file.size(paths), modified = as.numeric(file.mtime(paths)))
    if (!all(source$available) && format == "fastq") {
        saved <- file.path(candidate_cache, paste0(id, ".tsv"))
        if (!file.exists(saved)) stop("No complete pairs or retained candidates for ", id)
        reads <- fread(saved, header = FALSE, col.names = c("record", "n1", "n2", "read1", "read2"))
        events <- direct_hits(reads)
        stopifnot(!anyDuplicated(reads$record), setequal(reads$record, events$record))
        for (mate_id in 1:2) {
            n <- tabulate(match(events[mate == mate_id, record], reads$record), nrow(reads))
            stopifnot(all(n == reads[[paste0("n", mate_id)]]))
        }
        corrected <- describe(events, data.table(layout = character(), length = numeric(), frequency = numeric()), 1, "record")
        corrected$summary[, `:=`(pairs = NA_real_, valid_words = NA_real_)]
        result <- list(source = source, origin = "retained_candidates", corrected = corrected,
                       historical = corrected, events = events, mates = NULL,
                       candidate_sha = digest::digest(file = saved, algo = "sha256"))
    } else {
        stopifnot(all(source$available))
        stem <- file.path(tempdir(), id)
        stopifnot(system2(reader, shQuote(c(query, stem, format, paths))) == 0L)
        hits <- fread(paste0(stem, ".hits"))
        runs <- fread(paste0(stem, ".runs"), integer64 = "double")
        pairs <- if (format == "fasta") 0 else scan(paste0(stem, ".count"), quiet = TRUE)
        reads <- fread(paste0(stem, ".reads"))
        corrected <- describe(hits[offset >= 0], runs, pairs, "record")
        historical <- describe(hits, runs, pairs, "stream")
        mates <- NULL
        if (format != "fasta") {
            direct <- direct_hits(reads)
            target <- hits[offset >= 0]
            stopifnot(nrow(direct) == nrow(target), all(mapply(function(a,b) all(a == b), direct, target)))
            # Keep the matched read and location evidence for each release.
            names_loc <- c("R1_chr","R1_start","R1_mapq","R2_chr","R2_start","R2_mapq")
            mate_records <- function(events) {
                x <- events[, .(R1_hits = sum(mate == 1L), R2_hits = sum(mate == 2L)), by = .(pair_num = record)]
                cbind(x, reads[match(x$pair_num, record), ..names_loc])
            }
            mates <- list(corrected = mate_records(target), historical = mate_records(hits))
            saveRDS(reads[record %in% target$record, .(record, read1, read2)], paste0(prefix, ".rds"))
        }
        result <- list(source = source, origin = format, corrected = corrected,
                       historical = historical, events = hits, mates = mates, runs = runs)
    }
    print(result$corrected$summary)
    saveRDS(result, file.path(destination, paste0(id, ".rds")))
    cat("Saved", id, "coordinate-only evidence in", destination, "\n")
}
