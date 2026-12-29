# Rscript verification/core/signals.R
source("shared/formats.R")
source("verification/core/compare.R")
tables <- "02_chromatin_signals/tables"
ref <- "../results/core"
bins <- Sys.getenv("BAP1_BINS", "02_chromatin_signals/bins")
original <- file.path(Sys.getenv("BAP1_RETAINED", "/data2/codex/work/retained"), "signal")
stopifnot(normalizePath(bins) != normalizePath(original))
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))
tracks <- read_tsv(file.path(tables, "chromatin_tracks.tsv"))
# Headers, interval counts, hashes and every stored bin must match exactly.
# Text summaries allow 5e-12 absolute and 2e-13 relative to account for
# decimal export and linear interpolation of the order statistics at up
# to four million bins. Off-grid cases use the original decoder criterion.
check_summary <- function(name) {
  file <- paste0(name, ".tsv")
  a <- read_tsv(file.path(tables, file))
  b <- read_tsv(file.path(ref, file))
  if (name == "individual_tracks") a$note[a$note == ""] <- NA_character_
  fields <- intersect(c("mean","f_zero","q50","q90","q95","q99","q999","max","max_error"), names(a))
  compare_tables(a, b, name, intersect(c("track","chrom"), names(a)), fields, 5e-12, 2e-13)
}
checks <- do.call(rbind, lapply(c("tracks_qc", "tracks_pilot", "individual_tracks"), check_summary))
data.table::fwrite(checks, "verification/core/signal_summaries.tsv", sep = "\t")
print(checks[checks$failed > 0, ])
off <- read_tsv(file.path(tables, "off_grid.tsv"))
stopifnot(nrow(off) == nrow(tracks) * 19L * 6L, all(off$error <= 2e-5 + 5e-6 * abs(off$direct)))
cat("Largest absolute off-grid error", max(off$error), "\n")
compare_track <- function(id) {
  file <- paste0(id, ".h5")
  records <- lapply(paste0("chr", 1:19), function(chr) {
    old <- read_h5(file.path(original, file), chr)
    new <- read_h5(file.path(bins, file), chr)
    if (length(old) != length(new)) stop("Shape differs for ", id, " ", chr)
    bad <- old != new
    if (any(bad)) cat("First difference", id, chr, (which(bad)[1] - 1) * 50, "\n")
    data.frame(track = id, chrom = chr, n_bins = length(old), changed = sum(bad),
               max_difference = max(abs(new - old)))
  })
  cat(id, "complete\n")
  do.call(rbind, records)
}
comparisons <- parallel::mclapply(tracks$track, compare_track, mc.cores = workers)
stopifnot(all(vapply(comparisons, is.data.frame, TRUE)))
all_bins <- do.call(rbind, comparisons)
data.table::fwrite(all_bins, "verification/core/signal_bins.tsv", sep = "\t")
print(colSums(all_bins[3:5]))
stopifnot(all(all_bins$changed == 0), all(checks$failed == 0))
