# 66_noncg/section_66g1_reference_context.R
# How many potential cytosines and measured CpGs underlie each interval?
# Unit  one pilot interval or consecutive 10 kb tile on an autosome
# Inputs  66e2 bounds, mm10, 01b site grid, 02b tracks and two 03a masks
# Outputs  66_noncg/panel/{chr}.rds and direct sequence checks
# Working directory  research/R. Rscript 66_noncg/section_66g1_reference_context.R
# Set BAP1_BINS to the directory containing the regenerated 02b signal grids.

suppressPackageStartupMessages({ library(data.table); library(Rsamtools) })
source("66_noncg/pilot_windows.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/panel"
dir.create(out, showWarnings = FALSE)
regions <- readRDS("66_noncg/tables/pilot_regions.rds")
inventory <- readRDS("66_noncg/tables/pilot_header_counts.rds")
reference <- file.path(Sys.getenv("WORK", "/data2/codex/work"), "reference_data/mm10.fa")
lab <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c")
bins <- Sys.getenv("BAP1_BINS", "02_chromatin_signals/bins")
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
samples <- fread("01_measurements/tables/evoc_samples.tsv")
wider <- c("ac","me3","ub","gst","atac","k36me2","k36me3")
masks <- list(cre = file.path(lab, "tads/cre_artifact_blacklist.bed"),
              artifact = file.path(lab, "abc/reference/mm10_merged_blacklist.bed"))
mask <- lapply(masks, function(path) fread(path, header = FALSE, select = 1:3,
                              col.names = c("chrom","start","end")))
autosomes <- paste0("chr", 1:19)
targets <- strsplit(Sys.getenv("NONCG_CHROMS", paste(autosomes, collapse = ",")), ",", fixed = TRUE)[[1]]
stopifnot(all(targets %in% autosomes))
np <- reticulate::import("numpy", convert = FALSE)
h5 <- reticulate::import("h5py", convert = FALSE)

# 66g1.1  Keep tile identifiers negative and local to the chromosome --------
# A real interval retains its zero-based source index, including row 0.
requests <- function(ch) {
    file <- h5$File(region_file(ch), "r")
    on.exit(file$close())
    tiles <- read_region_matrix(file, "tiles")
    intervals <- regions[chr == ch, .(row, chrom = chr, start, end, center0, summit0)]
    stopifnot(identical(intervals$row, read_region_matrix(file, "row")))
    tiled <- data.table(row = -seq_len(length(tiles)-1L), chrom = ch,
                       start = head(tiles,-1L), end = tail(tiles,-1L))
    tiled[, center0 := (start + end) %/% 2L]
    rbind(intervals, tiled, fill = TRUE)
}

# 66g1.2  Count possible contexts even where no sequencing call exists ----
# An interval owns the cytosine base. The two following bases may lie
# outside the interval and are read from the full chromosome in 66d2 order.
motif_counts <- function(d, sequence) {
    n <- length(sequence)
    boundaries <- sort(unique(c(0L,d$start,d$end,n)), method = "radix")
    bins <- length(boundaries) - 1L
    counts <- matrix(0L, nrow = bins, ncol = 14L,
         dimnames = list(NULL, c(paste0("motif_",context_names), "n_gc_base", "n_N")))
    ref <- padded_reference(sequence)
    chunk <- 4000000L
    for (a in seq.int(0L, n - 1L, by = chunk)) {
        b <- min(n, a + chunk)
        bases <- base_code[as.integer(ref[(a + 3L):(b + 2L)]) + 1L]
        site <- which(bases %in% c(1L, 2L)) + a - 1L
        unknown <- which(is.na(bases)) + a - 1L
        core <- findInterval(site, boundaries)
        code <- context_at(ref, site)
        groups <- match(code, context_codes)
        cell <- core + bins * (groups - 1L)
        counts[, 1:12] <- counts[, 1:12] + matrix(tabulate(cell, bins * 12L), nrow = bins)
        counts[, 13] <- counts[, 13] + tabulate(core, bins)
        counts[, 14] <- counts[, 14] + tabulate(findInterval(unknown, boundaries), bins)
    }
    summed <- rbind(0L, apply(counts, 2, cumsum))
    result <- summed[match(d$end,boundaries), ] - summed[match(d$start,boundaries), ]
    stopifnot(all(rowSums(result[,1:12]) <= result[,13]), all(result >= 0L))
    as.data.table(result)
}
check_sequence <- function(sequence, d, motif) {
    # Count CAC and the reverse-strand GTG directly. For a reverse hit,
    # two flanking bases are to the left of the cytosine on the reference.
    take <- array_from_file(np$random$default_rng(88L)$choice(nrow(d), 100L, replace = FALSE)) + 1L
    probes <- rbindlist(lapply(take, function(i) {
        start <- d$start[i]
        end <- d$end[i]
        core <- subseq(sequence, start = start + 1L, end = end)
        right <- subseq(sequence, start = start + 1L, end = min(end + 2L, length(sequence)))
        left <- subseq(sequence, start = max(1L, start - 1L), end = end)
        gc <- sum(letterFrequency(core, letters = c("C","G")))
        cac <- countPattern("CAC", right) + countPattern("GTG", left)
        data.table(chrom = d$chrom[i], row = d$row[i], n_gc = gc, cac = cac,
                   counted_gc = motif$n_gc_base[i], counted_cac = motif$motif_CAC[i])
    }))
    bad <- probes[n_gc != counted_gc | cac != counted_cac]
    if (nrow(bad)) { print(bad[1]); stop("Sequence count error") }
    probes
}

# 66g1.3  Distinguish reference depth from the all-library common sites ---
# Preserve the historical asymmetric choice of [mid-r-1, mid+r+1) when
# counting reference CpGs near the center. These are counts, not rates.
dna_context <- function(ch, d) {
    site <- read_sites(ch)
    stopifnot(identical(dimnames(site$milli)[[2L]], samples$sample_id))
    values <- common_cpg_means(site, d$start, d$end)
    density <- list()
    for (radius in c(200L,300L,500L,1000L,2500L,5000L)) {
        density[[paste0("nref_", radius)]] <- site_bounds(site$pos,
          d$center0 - radius - 1L, d$center0 + radius + 1L)$n
    }
    for (name in names(mask)) {
        density[[paste0("core_",name)]] <- overlaps_bed(d, mask[[name]][chrom == ch])
    }
    list(measured = as.data.table(values), annotations = as.data.table(density))
}

# 66g1.4  Integrate each whole interval and the separate 5,001 bp window ---
# Both summaries count every covered base, including a fraction of each
# terminal 50 bp tile. Keep the single-precision measurement boundary.
measure_tracks <- function(ch, d) {
    size <- inventory$sizes[[ch]]
    observations <- list()
    for (i in seq_len(nrow(tracks))) {
        id <- tracks$track[i]
        signal <- read_track(ch, id, bins)
        observations[[id]] <- float32(signal_mean(signal, d$start, d$end))
        if (tracks$stage[i] == "adult" && tracks$mark[i] %in% wider) {
            start <- pmax(0L, d$center0 - 2500L)
            end <- pmin(size, d$center0 + 2501L)
            observations[[paste0(id, "_w5")]] <- float32(signal_mean(signal, start, end))
        }
    }
    as.data.table(observations)
}
for (ch in targets) {
    d <- requests(ch)
    size <- inventory$sizes[[ch]]
    stopifnot(all(d$start >= 0), all(d$end <= size), !anyDuplicated(d$row))
    sequence <- scanFa(reference, GRanges(ch,IRanges(1L,size)))[[1]]
    motif <- motif_counts(d, sequence)
    direct <- check_sequence(sequence, d, motif)
    write_precise(direct, file.path(out, paste0(ch,"_probes.tsv")))
    rm(sequence)
    dna <- dna_context(ch, d)
    signal <- measure_tracks(ch,d)
    values <- cbind(d, dna$measured[,1:2], dna$annotations, motif, dna$measured[, -(1:2)], signal)
    stopifnot(all(values$nref >= values$ncg), !anyDuplicated(names(values)))
    print(values[1, .(chrom,start,end,nref,ncg,motif_CAC,n_gc_base)])
    saveRDS(values, file.path(out, paste0(ch,".rds")))
    cat("Saved", ch, nrow(values), "intervals and", ncol(values), "measurements in", out, "\n")
    rm(values, d, dna, signal, motif)
    invisible(gc(FALSE))
}
