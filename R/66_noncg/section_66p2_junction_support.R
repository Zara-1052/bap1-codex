# 66_noncg/section_66p2_junction_support.R
# Are matches to the suspect pUC19 interval accompanied by the same flanks as in evoC?
# Unit  one read pair and each distinct observed flank length
# Inputs  66p1 candidates, earlier H3K27ac candidate pairs, 50b clip hashes
# Outputs  66_noncg/tables/puc19_* and control_input_support.tsv
# Working directory  research/R. Rscript 66_noncg/section_66p2_junction_support.R
# Use the same private TMPDIR or NONCG_READS directory as 66p1.

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("66_noncg/control_reads.R")
setDTthreads(1L)
out <- "66_noncg/tables"
private <- Sys.getenv("NONCG_READS", file.path(Sys.getenv("TMPDIR"), "noncg_read_pairs"))
supplied <- Sys.getenv("NONCG_CANDIDATES", file.path(Sys.getenv("WORK", "/data2/codex/work"), "scratch/noncg/hits"))
control_fasta <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"),
                           "mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa")
consensus <- fread("50_assay_controls/tables/clip_hashes.tsv")
setnames(consensus, "k", "length")
# These are the recorded numbers of read pairs screened when all FASTQs
# were present. They cannot be recovered by counting only retained hits.
source_log <- "../investigations/noncg/logs/control_match.log"
ids <- sort(sub("[.]rds$", "", list.files(file.path(out, "control"), pattern = "^(ATAC|H3K27ac).*rds$")), method = "radix")
stopifnot(length(ids) == 20L)
left <- 237L
right <- 309L
width <- 31L
lengths_to_test <- seq(10L, 40L, by = 5L)
puc <- as.character(Biostrings::readDNAStringSet(control_fasta)[["plasmid_puc19c"]])
word_starts <- 0:(nchar(puc) - width)
dictionary <- substring(puc, word_starts + 1L, word_starts + width)
stopifnot(!anyDuplicated(dictionary))
cat("CpG starts in the reported interval, zero-based",
    which(substring(puc, (left + 1L):right, (left + 2L):(right + 1L)) == "CG") + left - 1L, "\n")

# 66p2.1  Recount each complete word independently in all four orientations
# A read offset minus a reference offset identifies one ungapped placement.
# For a flank, the word must abut the corresponding boundary exactly.
read_placement <- function(sequence) {
    if (nchar(sequence) < width) return(list(hits = integer(), full = FALSE, flanks = NULL))
    i <- 0:(nchar(sequence) - width)
    j <- match(substring(sequence, i + 1L, i + width), dictionary) - 1L
    h <- which(!is.na(j))
    inside <- h[j[h] >= left & j[h] + width <= right]
    offsets <- unique(i[inside] - j[inside])
    flanks <- list()
    full <- FALSE
    for (offset in offsets) {
        l <- left + offset
        r <- right + offset
        covers_left <- l >= 0L && l + width <= nchar(sequence) &&
            substr(sequence, l + 1L, l + width) == substr(puc, left + 1L, left + width)
        covers_right <- r <= nchar(sequence) && r >= width &&
            substr(sequence, r - width + 1L, r) == substr(puc, right - width + 1L, right)
        if (covers_left && covers_right && substr(sequence, l + 1L, r) == substr(puc, left + 1L, right)) full <- TRUE
        for (side in c("left","right")) {
            if ((side == "left" && !covers_left) || (side == "right" && !covers_right)) next
            for (n in lengths_to_test) {
                start <- if (side == "left") left - n else right
                pos <- start + offset
                if (pos < 0L || pos + n > nchar(sequence)) next
                flank <- substr(sequence, pos + 1L, pos + n)
                if (grepl("N", flank, fixed = TRUE)) next
                reference <- substr(puc, start + 1L, start + n)
                flanks[[length(flanks) + 1L]] <- data.table(side, length = n, sha256 = sequence_hash(flank),
                                                          reference = flank == reference)
            }
        }
    }
    list(hits = j[h], full = full, flanks = rbindlist(flanks))
}

# 66p2.2  Deduplicate pUC19 positions and flank digests within each pair ----
# Pair identity and sequence identity give different measures of support.
# Only checksums and counts leave private working storage.
per_sample <- function(id) {
    evidence <- readRDS(file.path(out, "control", paste0(id, ".rds")))
    reads <- read_candidates(id, evidence, private, supplied)
    assay <- if (startsWith(id, "ATAC")) "ATAC" else "H3K27ac"
    genotype <- if (grepl("mut", tolower(id))) "mut" else "ctrl"
    repeated <- distinct <- integer(length(word_starts))
    pairs <- flanks <- list()
    for (k in seq_len(nrow(reads))) {
        a <- reads$read1[k]
        b <- reads$read2[k]
        placement <- lapply(c(a, reverse_dna(a), b, reverse_dna(b)), read_placement)
        positions <- unlist(lapply(placement, "[[", "hits"), use.names = FALSE)
        stopifnot(length(positions) > 0)
        repeated <- repeated + tabulate(positions + 1L, length(word_starts))
        distinct <- distinct + tabulate(unique(positions) + 1L, length(word_starts))
        identity <- data.table(sample = id, assay, genotype, pair_num = reads$record[k],
                               fragment_hash = sequence_hash(paste(a, b, sep = "|")))
        pairs[[k]] <- cbind(identity, data.table(n_words = length(positions),
          within = any(positions >= left & positions + width <= right),
          full = any(vapply(placement, "[[", TRUE, "full")),
          outside = any(positions + width <= left | positions >= right)))
        f <- unique(rbindlist(lapply(placement, "[[", "flanks")))
        if (nrow(f)) flanks[[k]] <- cbind(identity, f)
    }
    stopifnot(all(repeated == evidence$corrected$matches$n_word_matches),
              length(pairs) == evidence$corrected$summary$any)
    total <- evidence$corrected$summary$pairs
    if (evidence$origin == "retained_candidates") {
        logged <- grep(paste0("/", id, " pairs "), readLines(source_log), fixed = TRUE, value = TRUE)
        stopifnot(length(logged) == 1L)
        total <- as.numeric(strsplit(logged, " ", fixed = TRUE)[[1]][3])
        stopifnot(total >= max(reads$record))
    }
    table <- data.table(sample = id, assay, genotype, pairs = total,
        n_candidates = evidence$corrected$summary$any, n_positive = length(pairs))
    list(summary = table, pairs = rbindlist(pairs), flank = rbindlist(flanks), counts = distinct,
         origin = evidence$origin, legacy_candidates = evidence$historical$summary$any)
}
results <- setNames(lapply(ids, per_sample), ids)
support <- rbindlist(lapply(results, "[[", "summary"))
pairs <- rbindlist(lapply(results, "[[", "pairs"))
flanks <- rbindlist(lapply(results, "[[", "flank"))
counts <- as.data.table(lapply(results, "[[", "counts"))
counts <- cbind(data.table(start = word_starts), counts)
stopifnot(!anyDuplicated(pairs, by = c("sample","pair_num")),
          all(table(support$assay, support$genotype) == c(6,4,6,4)))

# 66p2.3  Require an exact flank consensus, then count pairs and sequences
# left20 and right20 need not describe the same pair. junction20 takes
# their union across all lengths of at least twenty bases.
join <- c("side","length","sha256")
stopifnot(!anyDuplicated(consensus, by = join))
flanks[, evoc := !is.na(consensus[flanks, on = join, which = TRUE])]
flanks[, long := evoc & length >= 20L]
number <- function(d, field = "pair_num") {
    counted <- d[, .(n = uniqueN(get(field))), by = sample]
    fcoalesce(counted$n[match(support$sample, counted$sample)], 0L)
}
support[, junction20 := number(flanks[long == TRUE])]
support[, junction20_unique := number(flanks[long == TRUE], "fragment_hash")]
for (edge in c("left", "right")) for (k in lengths_to_test) {
    support[, (paste0(edge, k)) := number(flanks[side == edge & length == k & evoc])]
}
for (flag in c("within","full","outside")) {
    s <- pairs[get(flag)]
    support[, (flag) := number(s)]
    support[, (paste0(flag,"_unique")) := number(s, "fragment_hash")]
}
flank_counts <- flanks[, .(n_samples = uniqueN(sample), n_pairs = .N, n_unique = uniqueN(fragment_hash)),
                   by = .(assay, genotype, side, length, sha256, reference)]
setorder(flank_counts, side, length, -n_samples, -n_unique, assay, genotype, sha256)
origin <- data.table(sample = ids, source = vapply(results, "[[", "", "origin"),
                     previous = vapply(results, function(x) as.numeric(x$legacy_candidates), 0),
                     whole_read = support$n_candidates)
origin[, extra_candidates := previous - whole_read]
historical <- copy(support)
historical[, n_candidates := origin$previous]
print(support[, .(libraries = .N, pairs = sum(pairs), junctions = sum(junction20),
                  sequences = sum(junction20_unique)), by = .(assay, genotype)])
print(origin[, .(samples = .N, extra = sum(extra_candidates)), by = source])
write_precise(support, file.path(out, "puc19_summary.tsv"))
write_precise(historical, file.path(out, "puc19_summary_previous.tsv"))
write_precise(pairs, file.path(out, "puc19_fragments.tsv"))
write_precise(flanks, file.path(out, "puc19_flank_hashes.tsv"))
write_precise(flank_counts, file.path(out, "puc19_flank_counts.tsv"))
write_precise(counts, file.path(out, "puc19_matching_pairs.tsv"))
write_precise(origin, file.path(out, "control_input_support.tsv"))
cat("Saved pair, word and flank support in", out, "\n")
