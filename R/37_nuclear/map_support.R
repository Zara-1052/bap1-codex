# 37_nuclear/map_support.R
# How many bases of each independently defined panel fall in each bin?
source("32_promoters/cooler.R")
source("37_nuclear/reference_regions.R")
nuclear_panels <- function(directory, transcripts) {
    read_loci <- function(name) fread(file.path(directory, paste0(name, "_loci.tsv.gz")))
    enh <- read_loci("enh")
    etv <- read_loci("etv_ac")
    genes <- fread(transcripts)
    labels <- list(enh = enh, gene = read_loci("gene"), ac = read_loci("ac"),
                   lab = read_loci("lab"), hgd = read_loci("hgd"),
                   strong = enh[group == "strong"], weak = enh[group == "weak"], NC = enh[group == "NC"],
                   etv_loss = etv[direction == "loss"], etv_gain = etv[direction == "gain"],
                   etv1_tx_loss = genes[group == "etv1_loss"], etv1_tx_gain = genes[group == "etv1_gain"],
                   brd4_tx_loss = genes[group == "brd4_loss"])
    # Use every autosomal source interval. Cleanliness is applied to
    # whole contact bins, after overlapping with these unmasked unions.
    lapply(labels, function(x) merge_regions(x[autosomal == TRUE]))
}
panel_fractions <- function(bins, unions, resolution) {
    grid <- as_bed_ranges(bins)
    out <- vapply(unions, function(target) {
        hits <- GenomicRanges::findOverlaps(grid, as_bed_ranges(target), ignore.strand = TRUE)
        i <- S4Vectors::queryHits(hits)
        j <- S4Vectors::subjectHits(hits)
        bp <- pmin(bins$end[i], target$end[j]) - pmax(bins$start[i], target$start[j])
        covered <- rowsum(bp, i, reorder = FALSE)
        amount <- numeric(nrow(bins))
        amount[as.integer(rownames(covered))] <- covered[, 1L]
        stopifnot(sum(amount) == sum(target$end - target$start), max(amount) <= resolution)
        amount / resolution
    }, numeric(nrow(bins)))
    stopifnot(max(abs(out[, "enh"] - rowSums(out[, c("strong", "weak", "NC")]))) < 1e-10)
    out
}

# Load the native balancing convention and convert every valid weight
# to a multiplier. Median normalization removes study-specific scaling.
read_grid <- function(path, resolution, field) {
    file <- open_cooler(path)
    on.exit(file$close())
    idx <- cooler_index(file, resolution)
    names <- ifelse(startsWith(idx$chromosomes, "chr"), idx$chromosomes, paste0("chr", idx$chromosomes))
    stopifnot(!anyDuplicated(names), all(idx$lengths[match(autosomes, names)] == chromosome_length[autosomes]))
    grid <- data.table(chrom = rep(names, diff(idx$offsets)),
                       start = as.integer(cooler_values(file[["bins/start"]])),
                       end = as.integer(cooler_values(file[["bins/end"]])))
    stopifnot(all(grid$start %% resolution == 0L), !anyDuplicated(grid, by = c("chrom", "start", "end")),
              all(rep(seq_along(names) - 1L, diff(idx$offsets)) == cooler_values(file[["bins/chrom"]])))
    for (ch in autosomes) {
        v <- grid[chrom == ch]
        stopifnot(all(v$start == (seq_len(nrow(v)) - 1L) * resolution),
                  all(v$end == pmin(v$start + resolution, chromosome_length[ch])))
    }
    native <- file[[paste0("bins/", field)]]
    divisive <- as.logical(reticulate::py_to_r(native$attrs[["divisive_weights"]]))
    if (field != "KR") stopifnot(isTRUE(reticulate::py_to_r(native$attrs[["converged"]])))
    weight <- cooler_values(native)
    weight[!is.finite(weight) | weight <= 0] <- NA_real_
    if (divisive) weight <- 1 / weight
    typical <- median(weight[grid$chrom %in% autosomes], na.rm = TRUE)
    list(bins = grid, weight = weight / typical, divisive = divisive, total = idx$total)
}

# Intersection masks preserve the same eligible bins across all libraries.
# For validation against published scores also retain the per-file masks.
prepare_support <- function(maps, label, unions) {
    resolution <- unique(maps$resolution)
    stopifnot(length(resolution) == 1L)
    weights <- list()
    rows <- list()
    for (i in seq_len(nrow(maps))) {
        sample <- maps$sample[i]
        x <- read_grid(maps$file[i], resolution, maps$normalization[i])
        if (i == 1L) bins <- x$bins
        stopifnot(identical(x$bins, bins), x$total == maps$total[i])
        weights[[sample]] <- x$weight
        valid <- is.finite(x$weight) & bins$chrom %in% autosomes
        scaled <- valid & x$weight >= .2 & x$weight <= 5
        rows[[i]] <- data.table(study = label, sample, file = maps$file[i], size = file.size(maps$file[i]),
                                total = x$total, normalization = maps$normalization[i], divisive = x$divisive,
                                autosomal_valid = sum(valid), within_scale = sum(scaled))
    }
    weights <- do.call(cbind, weights)
    valid <- is.finite(weights) & (bins$chrom %in% autosomes)
    full <- bins$end - bins$start == resolution
    clean <- GenomicRanges::countOverlaps(as_bed_ranges(bins), cre_mask) == 0L &
             GenomicRanges::countOverlaps(as_bed_ranges(bins), artifact_mask) == 0L
    scaled <- valid & weights >= .2 & weights <= 5
    common <- rowSums(scaled) == ncol(scaled) & full & clean
    fraction <- panel_fractions(bins, unions, resolution)
    sources <- rbindlist(rows)
    sources[, common := sum(common)]
    chosen <- valid
    if (label %in% c("lab100", "lab25", "public_common")) chosen[] <- common
    support <- data.table(study = label, panel = colnames(fraction), bp = resolution * colSums(fraction),
                         valid_bp = resolution * colSums(fraction[common, ]),
                         occupied = colSums(fraction > 0), usable = colSums(fraction[common, ] > 0))
    coverage <- rbindlist(lapply(seq_len(nrow(maps)), function(i) {
        keep <- chosen[, i]
        data.table(sample = maps$sample[i], panel = colnames(fraction), bp = resolution * colSums(fraction),
                   measured_bp = resolution * colSums(fraction[keep, ]), n_bins = sum(keep))
    }))
    list(label = label, sources = sources, resolution = resolution, bins = bins, fraction = fraction,
         weights = weights, clean = clean, full = full, valid = valid, scaled = scaled,
         common = common, chosen = chosen, support = support, coverage = coverage)
}
