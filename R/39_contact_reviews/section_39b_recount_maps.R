# 39_contact_reviews/section_39b_recount_maps.R
# Would another extraction choose the same triplets and contact scores?
# Unit  a 5 kb bin pair in one of six control maps, with implicit zeros
# Inputs  original Cooler files, 32a divisors and 32b marginals, 38 positions
# Outputs  tables/contact_check.tsv, coverage_check.tsv and map_review/
# Working directory  research/R. Rscript 39_contact_reviews/section_39b_recount_maps.R
#
# The direct reader uses HDF5 row pointers and an independent separation
# count. The stored scores from 38 are used only after this second count.

source("39_contact_reviews/direct_pixels.R")
source("38_gene_contacts/sites.R")
source("shared/precision.R")
folder <- "39_contact_reviews/tables"
out <- file.path(folder, "map_review")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
inputs <- "38_gene_contacts/tables"
maps <- "32_promoters/tables"
paths <- fread(file.path(maps, "cooler_sources.tsv"))
paths[, id := paste(age, sample, sep = "_")]
libraries <- paste0(rep(c("P13", "adult"), each = 3), "_ctrl_M", rep(1:3, 2))
chromosomes <- paste0("chr", 1:19)
first <- as.integer(Sys.getenv("PARTNER_MAP_FIRST", "1"))
stopifnot(first %in% 1:19)
mariner <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c")
names <- c("250123blacklist.bed", "mm10-blacklist.v2.bed", "cre_artifact_blacklist.bed")
spans <- readRDS(file.path(inputs, "reviewed_spans.rds"))
grid <- readRDS(file.path(inputs, "grid.rds"))
triplets <- readRDS(file.path(inputs, "triples.rds"))
peaks <- readRDS(file.path(inputs, "peak_contacts.rds"))
sites <- readRDS(file.path(inputs, "mirrors.rds"))
seeds <- readRDS(file.path(inputs, "direct_mirror.rds"))
mirrors <- fread(file.path(inputs, "mirror_pairs.tsv.gz"))
curves <- fread(file.path(inputs, "reference.tsv.gz"))
keys <- c("center", "same", "other", "focal", "partner", "inside15")

# 39b.1  Rebuild the eligibility mask in each chromosome --------------------
# The 5 kb source has a wider contact mask and the DNA study adds assembly
# gaps and the chr8 interval. Require valid depth and divisors in all six.
mask <- fread(file.path(inputs, "mask.tsv.gz"))[, .(chrom, start, end)]
for (bed in names) {
    x <- fread(file.path(mariner, "tads", bed), header = FALSE, select = 1:3, col.names = c("chrom", "start", "end"))
    mask <- rbind(mask, x)
}
coverage <- divisor <- index <- original <- list()
for (id in libraries) {
    path <- paths$path[match(id, paths$id)]
    original[[id]] <- open_cooler(path)
    index[[id]] <- cooler_index(original[[id]], 5000L)
    divisor[[id]] <- readRDS(file.path(maps, "ice", paste0(id, "_ice.rds")))
    coverage[[id]] <- readRDS(file.path(maps, "maps", paste0(id, "_coverage.rds")))
}
for (ch in chromosomes[first:19]) {
    chr <- coverage[[1]][chrom == ch, .(chrom, start, end = start + 5000L)]
    n <- nrow(chr)
    valid <- !overlaps_bed(chr, mask[chrom == ch])
    weights <- list()
    for (id in libraries) {
        k <- match(ch, index[[id]]$chromosomes)
        offset <- index[[id]]$offsets[k]
        weights[[id]] <- divisor[[id]][offset + seq_len(n)]
        w <- weights[[id]]
        depth <- coverage[[id]][chrom == ch, mid + far]
        valid <- valid & is.finite(w) & w > 0 & depth >= .2 * median(depth) & depth <= 4 * median(depth)
    }
    safe <- as.vector(stats::filter(as.numeric(valid), rep(1, 3L))) == 3L
    safe[is.na(safe)] <- FALSE

    # 39b.2  Assign outside partners and reflect them into the focal gene ----
    # Every grid bin must occur in at least one triplet. Reassign the peak
    # pairs separately, since binning alone can remove either original arm.
    tested <- spans$genes[chrom == ch & keep == TRUE]
    g <- grid[chrom == ch]
    t <- triplets[chrom == ch]
    m <- sites[chrom == ch]
    reconstructed <- rebuild_triplets(tested, read_genic(ch), safe)
    picked <- g$start %/% 5000L + 1L
    stopifnot(all(reconstructed$used[picked]), all(reconstructed$n[picked] == g$n),
        all(reconstructed$genes[picked] == g$gene), all(reconstructed$whole[picked] == g$whole))
    check <- t[order(center, other), ..keys]
    stopifnot(nrow(check) == nrow(reconstructed$table),
        all(vapply(keys, function(key) all(check[[key]] == reconstructed$table[[key]]), logical(1))),
        all(sort(unique(c(check$center, check$same, check$other))) + 1L == picked))
    offered <- mirrors[chrom == ch]
    center <- as.integer(seeds$center[match(offered$peak, seeds$peak)] %/% 5000L)
    inside <- safe[center + 1L]
    for (side in c("same", "neighbor")) {
        other <- offered[[side]] %/% 5000L
        inside <- inside & safe[other + 1L] & abs(center - other) >= 4L & abs(center - other) <= 100L
    }
    offered[, center_bin := center]
    retained <- offered[inside]
    retained <- retained[peak %in% retained[, .N, by = peak][N >= 10L, peak]]
    stopifnot(identical(retained$peak, m$peak), identical(retained$same, m$pos1), identical(retained$neighbor, m$pos2),
        identical(retained$center_bin, m$center), all(m$same == m$pos1 %/% 5000L), all(m$other == m$pos2 %/% 5000L))
    eligibility <- data.table(chrom = ch, valid = sum(valid), tested = sum(reconstructed$used), seen = nrow(g),
        triples = nrow(t), genes = uniqueN(t$focal), peaks = uniqueN(m$peak), mirrors = nrow(m))
    print(eligibility)

    # 39b.3  Every stored score receives an independent raw-pixel check -----
    # The primary grid retained float32 values. Peak estimates were stored
    # after double-precision averaging over repeated 5 kb pair assignments.
    comparisons <- list()
    for (id in libraries) {
        w <- weights[[id]]
        recovered <- direct_diagonals(original[[id]], index[[id]], ch, w)
        expected <- coverage[[id]][chrom == ch, mid + far]
        stopifnot(all(recovered$depth == expected))
        q <- normalize_diagonals(recovered$counts, w, valid)
        reference <- curves[chrom == ch & sample == id][order(lag5)]
        stopifnot(identical(q$curve$lag5, reference$lag5), all(q$curve$pairs == reference$pairs))
        for (field in c("raw_avg", "ice_avg")) {
            stopifnot(all(abs(reference[[field]] - q$curve[[field]]) <= 1e-8 + 1e-12 * abs(reference[[field]])))
        }
        errors <- cells <- list()
        for (side in c("same", "other")) {
            z <- score_diagonals(q, t$center, t[[side]])
            fields <- paste(id, colnames(z), side, sep = "_")
            study <- as.matrix(t[, ..fields])
            delta <- abs(z - study)
            stopifnot(all(delta <= 1e-10 + 1e-7 * abs(z)))
            errors[[side]] <- max(delta)
            cells[[side]] <- length(z)
            y <- score_diagonals(q, m$center, m[[side]])
            levels <- sort(unique(m$peak))
            means <- rowsum(y, m$peak) / tabulate(match(m$peak, levels))
            study <- as.matrix(peaks[match(levels, peak), ..fields])
            delta <- abs(means - study)
            stopifnot(all(delta <= 1e-10 + 1e-10 * abs(means)))
            errors[[paste(side, "peak")]] <- max(delta)
            cells[[paste(side, "peak")]] <- length(means)
        }
        comparisons[[id]] <- data.table(chrom = ch, library = id, cv_raw = recovered$cv_raw,
            cv_ice = recovered$cv_ice, individual_values = sum(unlist(cells)), max_abs = max(unlist(errors)))
        cat(ch, id, sum(unlist(cells)), "values, largest difference", max(unlist(errors)), "\n")
    }
    saveRDS(list(regions = eligibility, comparisons = rbindlist(comparisons), valid = valid, safe = safe,
        identities = check), file.path(out, paste0(ch, ".rds")))
}
for (h in original) h$close()
records <- lapply(chromosomes, function(ch) readRDS(file.path(out, paste0(ch, ".rds"))))
write_precise(rbindlist(lapply(records, "[[", "comparisons")), file.path(folder, "contact_check.tsv"))
fwrite(rbindlist(lapply(records, "[[", "regions")), file.path(folder, "coverage_check.tsv"), sep = "\t")
cat("Saved independent contact scores and interval checks in", folder, "\n")
