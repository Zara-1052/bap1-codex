# 66_noncg/section_66e2_measure_windows.R
# How do the pilot measurements vary inside and near genes or chromatin peaks?
# Unit  interval by window, chemistry, animal and one of twelve non-CG triplets
# Inputs  66d2 observed sites, 66d3 QC and 66e1 interval definitions
# Outputs  66_noncg/windows/{chr}.h5 and direct probe counts for nine windows
# Working directory  research/R. Rscript 66_noncg/section_66e2_measure_windows.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/pilot_windows.R")
source("shared/precision.R")
setDTthreads(1L)
tables <- "66_noncg/tables"
out <- "66_noncg/windows"
dir.create(out, showWarnings = FALSE)
regions <- readRDS(file.path(tables, "pilot_regions.rds"))
inventory <- readRDS(file.path(tables, "pilot_header_counts.rds"))
qc <- fread(file.path(tables, "pilot_extract_qc.tsv"), colClasses = c(source_mtime = "character"))
autosomes <- paste0("chr", 1:19)
targets <- strsplit(Sys.getenv("NONCG_CHROMS", paste(autosomes, collapse = ",")), ",", fixed = TRUE)[[1]]
stopifnot(all(targets %in% autosomes), nrow(qc) == 152L)
np <- reticulate::import("numpy", convert = FALSE)
h5 <- reticulate::import("h5py", convert = FALSE)

# 66e2.1  Inspect one gene, its first two flanks and the one-base check ----
example <- regions[feature == "gene" & gene_name == "Xkr4"]
print(example[, .(row, chr, start, end, width)])
print(pilot_boundaries(example, inventory$sizes[[example$chr]])[1:3])

# 66e2.2  Split at every requested boundary, including 10 kb tile edges ----
# A site on the right edge belongs to the next interval. A site can enter
# more than one feature when genes or ChIP-seq intervals overlap.
measure_chromosome <- function(ch) {
    d <- regions[chr == ch]
    size <- inventory$sizes[[ch]]
    windows <- pilot_boundaries(d, size)
    stopifnot(identical(names(windows), all_zones))
    tiles <- c(seq.int(0L, size - 1L, by = 10000L), size)
    boundaries <- sort(unique(c(unlist(windows, use.names = FALSE), tiles)), method = "radix")
    index <- lapply(windows, function(w) matrix(match(w, boundaries), ncol = 4L))
    tile_row <- match(tiles, boundaries)
    stopifnot(!anyNA(tile_row), all(vapply(index, function(m) !anyNA(m), TRUE)))
    rng <- np$random$default_rng(as.integer(330L + match(ch, autosomes)))
    f <- h5$File(region_file(ch), "w")
    on.exit(f$close())
    write_region_matrix(f, "row", d$row, "int32")
    write_region_matrix(f, "tiles", tiles, "int32")
    attributes <- f$attrs
    attributes$`__setitem__`("labels", as.list(context_names))
    attributes$`__setitem__`("zones", as.list(all_zones))
    attributes$`__setitem__`("track_names", as.list(pilot_tracks))
    stopifnot(identical(as.character(unlist(reticulate::py_to_r(attributes[["labels"]]))), context_names))
    probes <- list()

    # 66e2.3  Extract each library separately, before any group comparisons
    for (id in pilot_tracks) {
        x <- read_pilot_sites(ch, id)
        stopifnot(length(x$p) == qc[chr == ch & track == id, n_obs])
        cumulative <- site_prefix(x, boundaries)
        for (label in all_zones) {
            n <- window_difference(cumulative$n, index[[label]])
            m <- window_difference(cumulative$m, index[[label]])
            stopifnot(all(n >= 0L), min(m) >= -1e-7, all(m <= n + 1e-7))
            write_region_matrix(f, paste(id,"n",label,sep = "/"), n, "int32")
            write_region_matrix(f, paste(id,"m",label,sep = "/"), m, "float64")
        }
        for (field in c("n","m")) {
            values <- diff(cumulative[[field]][tile_row, , drop = FALSE])
            write_region_matrix(f, paste(id,field,"tiles",sep = "/"), values, if (field == "n") "int32" else "float64")
        }

        # 66e2.4  Check 40 region and window pairs by direct position lookup
        zone_id <- array_from_file(rng$integers(0L, length(windows), 40L)) + 1L
        row_id <- array_from_file(rng$integers(0L, nrow(d), 40L)) + 1L
        probes[[id]] <- rbindlist(lapply(seq_along(row_id), function(j) {
            r <- row_id[j]
            label <- all_zones[zone_id[j]]
            direct <- count_direct(x, windows[[label]][r, ])
            compare <- index[[label]][r, , drop = FALSE]
            n <- window_difference(cumulative$n, compare)
            m <- window_difference(cumulative$m, compare)
            stopifnot(all(n == direct$n), max(abs(m - direct$m)) <= 1e-7)
            data.table(chr = ch, track = id, draw = j, row = d$row[r], zone = label,
                       n = sum(n), total = sum(m), max_error = max(abs(m - direct$m)))
        }))
        cat(ch, id, nrow(d), "intervals,", length(tiles) - 1L, "tiles\n")
        rm(x, cumulative)
        invisible(gc(FALSE))
    }
    rbindlist(probes)
}
for (ch in targets) {
    checks <- measure_chromosome(ch)
    write_precise(checks, file.path(out, paste0(ch,"_checks.tsv")))
    cat("Saved", region_file(ch), "with", nrow(checks), "direct comparisons\n")
}
