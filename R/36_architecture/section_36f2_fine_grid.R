# 36_architecture/section_36f2_fine_grid.R
# Does long-range preference depend on grouping contacts into megabases?
# Unit  100 kb cis offset class within each 1 Mb source region and library
# Inputs  36a1 map list and grid, 36c profiles, 33g1 trans support, raw Coolers
# Outputs  36_architecture/tables/fine/ per library and recheck.tsv
# Working directory  research/R. Rscript 36_architecture/section_36f2_fine_grid.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/measurement_tables.R")
source("36_architecture/megabases.R")
source("36_architecture/fine_contacts.R")
setDTthreads(1L)
out <- "36_architecture/tables"
dir.create(file.path(out, "fine"), showWarnings = FALSE)
grid <- readRDS(file.path(out, "grid.rds"))
profiles <- after_export(readRDS(file.path(out, "lab_profiles.rds")))
design <- fread(file.path(out, "libraries.tsv"))
panels <- readRDS("33_compartments/tables/trans_panels.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "1"))
requested <- strsplit(Sys.getenv("HIC_MB_MAPS", ""), ",", fixed = TRUE)[[1]]
if (!length(requested)) requested <- design$id

# 36f2.1  Verify the two original scores directly from the sparse pixels ----
# With 100 kb bins the bin-center rounding and left-edge rule map to the
# same integer megabase. Omit the mitochondrial chromosome from both.
measure_file <- function(id) {
    file <- design$file[match(id, design$id)]
    map <- open_cooler(file)
    on.exit(map$close())
    index <- cooler_index(map, 100000L)
    bins <- trans_grid(map, panels$sizes)
    centers <- round((bins$start + 50000L) / 1e6) * 1e6
    positions <- data.table(chrom = bins$chrom, center = centers)
    mb_row <- grid[positions, on = .(chrom, center), which = TRUE]
    bins[, mb := mb_row]
    bad <- which(is.na(bins$mb) != (bins$chrom == "chrM"))
    if (length(bad)) { print(bins[bad[1L]]); stop("Unexpected grid assignment in ", id) }
    bins[is.na(mb), mb := nrow(grid) + 1L]
    bins[, supported := (mb - 1L) %in% profiles$idx]
    bins[, valid := !is.na(panels$stable[bins, on = trans_key, which = TRUE])]
    observed <- coarse_recount(map, bins, index, grid)[profiles$idx + 1L, ]
    color <- observed[, "cpg"] / observed[, "pairs"]
    ratio <- observed[, "ultra"] / observed[, "near"]
    score <- profiles[[paste0("raw_color_", id)]]
    relative <- profiles[[paste0("raw_w_ultra_", id)]] / profiles[[paste0("raw_w_near_", id)]]
    stopifnot(all(abs(color - score) <= 1e-8 + 5e-9 * abs(color)),
              all(abs(ratio - relative) <= 1e-8 + 5e-9 * abs(ratio)))
    errors <- data.table(library = id, max_error_color = max(abs(color - score)),
                         max_error_ratio = max(abs(ratio - relative)))

    # 36f2.2  Measure distance before aggregation --------------------------
    # Count each endpoint for offsets 0.1–0.9, 1–9.9 and ≥10 Mb, retaining
    # the three masks and the observed / expected sensitivity separately.
    counts <- fine_counts(map, bins, index, nrow(grid) + 1L)[profiles$idx + 1L, , ]
    stopifnot(all(is.finite(counts)), min(counts) > 0)
    saveRDS(list(idx = profiles$idx, counts = counts, coarse = observed, errors = errors),
            file.path(out, "fine", paste0(id, ".rds")))
    cat("Saved", id, "with largest direct discrepancy", max(abs(color - score)), "CGs per million\n")
    errors
}
checks <- parallel::mclapply(requested, measure_file, mc.cores = workers, mc.preschedule = FALSE)
bad <- which(!vapply(checks, is.data.frame, TRUE))
if (length(bad)) stop("Contact recount failed for ", requested[bad[1]], " ", checks[[bad[1]]])
recheck <- rbindlist(checks)
print(recheck)
if (identical(requested, design$id)) write_precise(recheck, file.path(out, "recheck.tsv"))
