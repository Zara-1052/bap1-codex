# 03_regions/section_03b_measure_intervals.R
# How much modified DNA and chromatin signal fall in each region?
# Unit: one named interval and one library, with shared CpG positions.
# Inputs: 01b sites, 02a tracks, 02b grid, 03a coordinates and assembly lengths.
# Outputs: 03_regions/{panels,tiles}/*.rds, tables/panel_summary.tsv and
# tables/tile_summary.tsv. RDS files preserve names, types and missing values.
# Working directory: research/R
# Rscript 03_regions/section_03b_measure_intervals.R

source("shared/measurements.R")
tables <- "03_regions/tables"
panels <- "03_regions/panels"
tiles <- "03_regions/tiles"
for (folder in c(panels, tiles)) dir.create(folder, recursive = TRUE, showWarnings = FALSE)
bins <- Sys.getenv("BAP1_BINS", "02_chromatin_signals/bins")
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))
catalog <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv")
autosomes <- paste0("chr", 1:19)
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)[autosomes]
data.table::setDTthreads(1)
marks <- c("ub", "ac", "atac", "me3", "ring")
radii <- c(core = 200L, near = 500L, local = 2000L)
absent <- catalog$track[!file.exists(file.path(bins, paste0(catalog$track, ".h5")))]
if (length(absent)) stop("Missing 02b grid for ", absent[1])

# 1. Rows refer to the autosomal table before invalid summits are removed.
# A centered window includes its center and both endpoints. A TSS window
# has equal half-open arms of 1,000 bp each.
region_windows <- function(name, window) {
  x <- data.table::fread(file.path(tables, paste0(name, ".tsv.gz")), data.table = FALSE,
                         na.strings = "NA", check.names = FALSE)
  x$row <- seq_len(nrow(x)) - 1L
  if (window %in% names(radii)) {
    if ("valid_summit" %in% names(x)) x <- x[x$valid_summit, ]
    x$start <- x$center - radii[[window]]
    x$end <- x$center + radii[[window]] + 1L
  } else if (window == "tss") {
    x$start <- x$tss - 1000L
    x$end <- x$tss + 1000L
  } else if (window != "body") stop("Unknown window ", window)
  stopifnot(all(x$start >= 0 & x$end <= sizes[x$chrom] & x$end > x$start))
  rownames(x) <- NULL
  x
}
ub_core <- region_windows("ub", "core")
print(head(ub_core[c("chrom", "start", "end", "source_row", "row", "clean")]))

# 2. Inspect one summit in a single pool. CpGs are equally weighted in a
# region regardless of read depth. A region without a common site receives NA.
example <- ub_core[1, ]
site <- read_sites(example$chrom)
inside <- site$pos >= example$start & site$pos < example$end
first_library <- dimnames(site$milli)[[2]][1]
example_calls <- data.frame(pos = site$pos[inside], common = site$common[inside],
                            site$milli[inside, first_library, , drop = TRUE] / 1000)
print(head(example_calls))
cat(first_library, "common-site mean 5hmCG", mean(example_calls$hmc[example_calls$common]), "\n")
first_track <- catalog$track[1]
signal <- read_track(example$chrom, first_track, bins)
cat(first_track, "base-weighted mean", signal_mean(signal, example$start, example$end), "\n")

# 3. Keep the full intervals and centered summaries separately. One CpG
# may contribute to multiple overlapping intervals. Only the 1 kb tiles
# partition each chromosome.
definitions <- list()
for (mark in marks) {
  for (window in c("body", names(radii))) {
    definitions[[paste(mark, window, sep = "_")]] <- region_windows(mark, window)
  }
}
definitions$genes_body <- region_windows("genes", "body")
definitions$genes_tss <- region_windows("genes", "tss")
definitions$islands_body <- region_windows("islands", "body")
definitions$ctcf_core <- region_windows("ctcf", "core")
requested <- dplyr::bind_rows(lapply(definitions, function(x) x[c("chrom", "start", "end", "row")]),
                              .id = "panel")
requested$index <- seq_len(nrow(requested))
cat(nrow(requested), "intervals in", length(definitions), "panels\n")

# 4. Compute the site and signal means on the same rows. A tile contributes
# every CpG exactly once, including the final short tile.
measure_chromosome <- function(chr) {
  regions <- requested[requested$chrom == chr, ]
  starts <- seq.int(0L, sizes[chr] - 1L, by = 1000L)
  bins1k <- data.frame(chrom = chr, start = starts, end = pmin(starts + 1000L, sizes[chr]))
  bounds <- rbind(regions[c("chrom", "start", "end")], bins1k)
  site <- read_sites(chr)
  dna <- common_cpg_means(site, bounds$start, bounds$end)
  library_means <- chromatin_means(chr, bounds$start, bounds$end, catalog$track, bins)
  in_panel <- seq_len(nrow(regions))
  tile_rows <- nrow(regions) + seq_len(nrow(bins1k))
  stopifnot(sum(dna$ncg[tile_rows]) == sum(site$common),
            sum(dna$nref[tile_rows]) == length(site$pos),
            all(vapply(dna[-(1:2)], function(v) all(is.na(v) == (dna$ncg == 0)), TRUE)),
            all(vapply(library_means, function(v) all(is.finite(v) & v >= -1e-7), TRUE)))
  saveRDS(cbind(bins1k, dna[tile_rows, ], library_means[tile_rows, ]),
          file.path(tiles, paste0(chr, ".rds")))
  cat(chr, length(in_panel), "intervals,", nrow(bins1k), "tiles,", sum(site$common), "common CpGs\n")
  list(panel = cbind(index = regions$index, dna[in_panel, ], library_means[in_panel, ]),
       summary = data.frame(chrom = chr, tiles = nrow(bins1k), intervals = nrow(regions),
                            reference = length(site$pos), common = sum(site$common)))
}
measurements <- parallel::mclapply(autosomes, measure_chromosome, mc.cores = workers, mc.preschedule = FALSE)
failed <- which(!vapply(measurements, is.list, TRUE))
if (length(failed)) stop(autosomes[failed[1]], " ", measurements[[failed[1]]])
tile_qc <- dplyr::bind_rows(lapply(measurements, "[[", "summary"))
data.table::fwrite(tile_qc, file.path(tables, "tile_summary.tsv"), sep = "\t")

# 5. Restore the source order. The same numerical row can identify different
# regions in different panels, so always carry the panel with its row.
values <- dplyr::bind_rows(lapply(measurements, "[[", "panel"))
values <- values[order(values$index), ]
stopifnot(identical(values$index, requested$index))
summary_rows <- list()
for (label in names(definitions)) {
  i <- which(requested$panel == label)
  x <- definitions[[label]]
  stopifnot(identical(x$row, requested$row[i]), identical(x$chrom, requested$chrom[i]),
            all(x$start == requested$start[i]), all(x$end == requested$end[i]))
  panel <- cbind(x, values[i, -1, drop = FALSE])
  rownames(panel) <- NULL
  saveRDS(panel, file.path(panels, paste0(label, ".rds")))
  summary_rows[[label]] <- data.frame(name = sub("_.*", "", label), window = sub(".*_", "", label),
    rows = nrow(panel), n_common_positive = sum(panel$ncg > 0), n_all = sum(panel$nref),
    n_common = sum(panel$ncg), path = paste0(label, ".rds"))
}
panel_summary <- dplyr::bind_rows(summary_rows)
print(panel_summary)
data.table::fwrite(panel_summary, file.path(tables, "panel_summary.tsv"), sep = "\t")
cat("Saved R matrices in", panels, "and", tiles, "\n")
