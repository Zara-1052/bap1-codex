# 66_noncg/section_66d2_pilot_sites.R
# In which strand-oriented non-CG context was each observed fraction measured?
# Unit  an observed base in an autosomal BigWig, including explicit zeroes
# Inputs  66d1 inventory, mm10 and original pilot tracks
# Outputs  66_noncg/sites/{chromosome}/{track}.h5 and per-track quality reports
# Working directory  research/R. Rscript 66_noncg/section_66d2_pilot_sites.R

suppressPackageStartupMessages({ library(data.table); library(Rsamtools) })
source("66_noncg/pilot_sites.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/sites"
inventory <- readRDS("66_noncg/tables/pilot_header_counts.rds")
reference <- file.path(Sys.getenv("WORK", "/data2/codex/work"), "reference_data/mm10.fa")
decoder <- file.path(Sys.getenv("MARINER", "/data2/codex/work/environments/mariner_env"), "bin/bigWigToBedGraph")
chunk <- 6000000L
autosomes <- paste0("chr", 1:19)
targets <- strsplit(Sys.getenv("NONCG_CHROMS", paste(autosomes, collapse = ",")), ",", fixed = TRUE)[[1]]
tracks <- strsplit(Sys.getenv("NONCG_PILOT_TRACKS", paste(pilot_tracks, collapse = ",")), ",", fixed = TRUE)[[1]]
stopifnot(all(targets %in% autosomes), all(tracks %in% pilot_tracks))
pybw <- reticulate::import("pyBigWig", convert = FALSE)

# 66d2.1  A site on the reverse strand is a G on the mm10 forward strand
# and its two followers are the complements to the left. Mask CGs and
# incomplete triplets without dropping their position in the raw array.
extract_track <- function(ch, sequence, reference_code, track, path) {
    n <- length(sequence)
    reader <- pybw$open(path)
    on.exit(reader$close())
    stopifnot(reticulate::py_to_r(reader$chroms(ch)) == n)
    # The WGBS R-tree can return an empty chromosome for chr10–19.
    # Use UCSC on those chromosomes, with every count reconciled to its log.
    use_ucsc <- startsWith(track, "wgbs") && as.integer(sub("chr","", ch)) >= 10L
    if (use_ucsc) runs <- ucsc_runs(path, ch, n, decoder)
    rows <- contexts <- observations <- probes <- list()
    total <- 0
    for (a in seq.int(0L, n - 1L, by = chunk)) {
        b <- min(a + chunk, n)
        if (use_ucsc) {
            restored <- expand_runs(runs, a, b)
            p <- restored$p
            v <- restored$v
        } else {
            block <- array_from_file(reader$values(ch, a, b, numpy = TRUE))
            stopifnot(length(block) == b - a)
            ix <- which(is.finite(block))
            p <- ix + a - 1L
            v <- block[ix]
        }
        if (!length(p)) next
        stopifnot(all(is.finite(v)), all(v >= 0 & v <= 1), all(diff(p) > 0))
        code <- context_at(reference_code, p)
        # Three evenly spaced sites per nonempty block. Use substring
        # orientation and exact decoder queries, independently of the sums.
        take <- head(seq.int(1L, length(p), by = max(1L, length(p) %/% 3L)), 3L)
        direct <- direct_context(sequence, p[take])
        if (use_ucsc) {
            r <- findInterval(p[take], runs$start)
            stopifnot(all(r > 0L), all(p[take] < runs$end[r]))
            check <- runs$value[r]
        } else {
            check <- vapply(p[take], function(pos) {
                region <- unlist(reticulate::py_to_r(reader$intervals(ch, as.integer(pos), as.integer(pos + 1L))))
                stopifnot(length(region) == 3L, region[1] == pos, region[2] == pos + 1L)
                region[3]
            }, 0)
        }
        stopifnot(identical(direct, code[take]), all(v[take] == check))
        key <- as.character(a)
        probes[[key]] <- data.table(position = p[take], code = direct, observed = v[take], checked = check)
        rows[[key]] <- p
        contexts[[key]] <- code
        observations[[key]] <- v
        total <- total + sum(v)
    }
    p <- unlist(rows, use.names = FALSE)
    c <- unlist(contexts, use.names = FALSE)
    v <- unlist(observations, use.names = FALSE)
    checks <- rbindlist(probes)
    stopifnot(length(p) > 0L, mean(c == 16L) <= .001, !is.unsorted(p, strictly = TRUE))
    if (startsWith(track, "wgbs")) stopifnot(length(p) == inventory$logged[[track]][ch])
    summary <- data.table(chr = ch, track, n_obs = length(p), n_invalid = sum(c == 16L),
               positive = sum(v > 0), sum_fraction = total, validated = nrow(checks),
               decoder = if (use_ucsc) "UCSC" else "pyBigWig")
    list(p = p, c = c, v = v, checks = checks, summary = summary)
}

# 66d2.2  Process one library and chromosome at a time ---------------------
# Each HDF5 file is independently readable. A separate verification
# compares all positions, codes and fractions to the frozen extraction.
for (ch in targets) {
    size <- inventory$sizes[[ch]]
    region <- GenomicRanges::GRanges(ch, IRanges::IRanges(1L, size))
    sequence <- Rsamtools::scanFa(reference, param = region)[[1L]]
    stopifnot(length(sequence) == size)
    ref <- padded_reference(sequence)
    directory <- file.path(out, ch)
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    for (track in tracks) {
        source_file <- inventory$tracks$path[match(track, inventory$tracks$track)]
        record <- extract_track(ch, sequence, ref, track, source_file)
        stem <- file.path(directory, track)
        write_pilot_sites(paste0(stem, ".h5"), record$p, record$c, record$v)
        write_precise(record$checks, paste0(stem, "_probes.tsv"))
        write_precise(record$summary, paste0(stem, "_counts.tsv"))
        cat("Saved", ch, track, record$summary$n_obs, "sites with",
            record$summary$n_invalid, "unassigned contexts\n")
        rm(record)
        invisible(gc(FALSE))
    }
}
