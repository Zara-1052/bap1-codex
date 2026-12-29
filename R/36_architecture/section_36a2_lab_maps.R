# 36_architecture/section_36a2_lab_maps.R
# How much of each library reaches distant regions on the same chromosome?
# Unit  one unordered pair of mm10 megabases in a Hi-C library
# Inputs  36a1 grid and file list, lab Coolers, 33g1 trans panel, 32b fine maps
# Outputs  36_architecture/tables/maps/ by library and lab_depth.tsv
# Working directory  research/R. Rscript 36_architecture/section_36a2_lab_maps.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("36_architecture/megabases.R")
source("33_compartments/trans_partners.R")
setDTthreads(1L)
out <- "36_architecture/tables"
dir.create(file.path(out, "maps"), showWarnings = FALSE)
grid <- readRDS(file.path(out, "grid.rds"))
design <- fread(file.path(out, "libraries.tsv"))
source_depth <- fread("32_promoters/tables/map_depth.tsv")
panels <- readRDS("33_compartments/tables/trans_panels.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "1"))
which_maps <- strsplit(Sys.getenv("HIC_MB_MAPS", ""), ",", fixed = TRUE)[[1]]
if (!length(which_maps)) which_maps <- design$id
stopifnot(all(which_maps %in% design$id), !anyDuplicated(which_maps))

# 36a2.1  Recover contacts below 10 kb from the 5 kb parent -----------------
# A 100 kb map alone cannot distinguish the closest offsets. The first
# two columns of each original band count same-bin and next-bin contacts.
nearby_contacts <- function(id) {
    counts <- vapply(autosomes, function(ch) {
        name <- paste0(id, "_", ch, ".rds")
        band <- readRDS(file.path("32_promoters/tables/maps", name))
        stopifnot(nrow(band) == ceiling(grid[chrom == ch, bases[1L]] / 5000))
        sum(band[, 1:2])
    }, 0)
    sum(counts)
}

# 36a2.2  Keep the complete counts and a second, balanced map --------------
# Each Cooler stores the upper triangle. A pair of 100 kb bins contributes
# once even if both endpoints collapse to the same megabase. Only balanced
# maps require the common 33g1 support at both ends.
one_library <- function(id) {
    which_row <- match(id, design$id)
    row <- design[which_row]
    depth <- source_depth[row, on = .(age, sample)]
    map <- open_cooler(row$file)
    on.exit(map$close())
    index <- cooler_index(map, 100000L)
    bins <- trans_grid(map, panels$sizes)
    sizes <- unique(grid[, .(chrom, bases)])
    stopifnot(all(sizes$bases == index$lengths[match(sizes$chrom, index$chromosomes)]))
    bins[, idx := megabase_index(chrom, start, grid)]
    bins[, valid := !is.na(panels$stable[bins, on = trans_key, which = TRUE])]
    stopifnot(all(is.na(bins$idx) == (bins$chrom == "chrM")),
              sum(bins$valid) == nrow(panels$stable), all(is.finite(bins$weight[bins$valid])))
    n <- nrow(grid)
    raw <- integer(n * (n + 1) / 2)
    balanced <- numeric(length(raw))
    total <- cis <- autosomal <- beyond <- 0
    pixels <- tail(index$first_pixel, 1L)
    for (lo in seq(0, pixels - 1, by = 2000000)) {
        hi <- min(lo + 2000000, pixels)
        x <- as.integer(cooler_values(map[["pixels/bin1_id"]], lo, hi)) + 1L
        y <- as.integer(cooler_values(map[["pixels/bin2_id"]], lo, hi)) + 1L
        count <- as.integer(cooler_values(map[["pixels/count"]], lo, hi))
        stopifnot(all(x <= y), all(count > 0))
        same <- bins$chrom[x] == bins$chrom[y]
        auto <- same & bins$chrom[x] %in% autosomes
        total <- total + sum(count)
        cis <- cis + sum(count[same])
        autosomal <- autosomal + sum(count[auto])
        beyond <- beyond + sum(count[auto & y - x >= 100L])
        cell <- contact_cell(bins$idx[x], bins$idx[y])
        present <- which(!is.na(cell))
        # Increment all repeated cells in source order. Start each partial
        # sum with its previous value to retain exact floating arithmetic.
        valid <- bins$valid[x] & bins$valid[y]
        weights <- as.numeric(count) * bins$weight[x] * bins$weight[y]
        weights[!valid] <- 0
        here <- cell[present]
        keys <- unique(here)
        add <- rowsum(rbind(cbind(raw[keys], balanced[keys]),
                            cbind(count[present], weights[present])),
                      c(keys, here), reorder = FALSE)
        raw[keys] <- as.integer(add[, 1L])
        balanced[keys] <- add[, 2L]
    }
    stopifnot(total == depth$total, cis == depth$cis, total == index$total,
              sum(raw) <= total, all(is.finite(balanced)))

    # The long-distance fraction uses a 10 Mb numerator from the 100 kb
    # grid and the 10 kb denominator from the two parent diagonals.
    excluded <- nearby_contacts(id)
    fraction <- beyond / (autosomal - excluded)
    summary <- data.table(sample = id, all = total, cis = cis, aut_cis = autosomal,
                          aut_10mb = beyond, aut_lt10kb = excluded, ultra = fraction, major = sum(raw))
    saveRDS(list(raw = raw, balanced = balanced, summary = summary),
            file.path(out, "maps", paste0(id, ".rds")))
    cat("Saved", id, "with", total, "pairs and long-range fraction", fraction, "\n")
    summary
}

# 36a2.3  Compare the distribution across individual libraries ------------
depths <- parallel::mclapply(which_maps, one_library, mc.cores = workers, mc.preschedule = FALSE)
bad <- which(!vapply(depths, is.data.frame, TRUE))
if (length(bad)) stop("Failed map ", which_maps[bad[1]], " ", depths[[bad[1]]])
lab_depth <- rbindlist(depths)
print(lab_depth)
if (identical(which_maps, design$id)) write_precise(lab_depth, file.path(out, "lab_depth.tsv"))
