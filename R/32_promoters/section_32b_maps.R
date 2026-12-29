# 32_promoters/section_32b_maps.R
# How many read pairs connect nearby bins and how often is each endpoint observed?
# Unit  one 5 kb mm10 bin or one contact between two bins, per library
# Inputs  individual Cooler maps listed in 32a and mm10 chromosome lengths
# Outputs  32_promoters/tables/maps/ by chromosome and library, map_depth.tsv
# Working directory  research/R. Rscript 32_promoters/section_32b_maps.R
# The 417 short cis diagonals per chromosome are saved as compressed matrices.

suppressPackageStartupMessages(library(data.table))
source("32_promoters/cooler.R")
setDTthreads(1L)
output <- "32_promoters/tables"
dir.create(file.path(output, "maps"), recursive = TRUE, showWarnings = FALSE)
sources <- fread(file.path(output, "cooler_sources.tsv"))
sizes <- fread(file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/peaks/mm10.chrom.sizes"),
               header = FALSE, col.names = c("chrom", "bp"))
autosomes <- paste0("chr", 1:19)
bin_bp <- 5000L
max_offset <- 416L
chunk_bins <- 2048L
categories <- c("near", "mid", "far", "trans")

# 32b.1  Look at the raw pixels, including bins with no observed pairs ---------
first_map <- open_cooler(sources$path[1])
first_index <- cooler_index(first_map, bin_bp)
first_pixels <- read_pixels(first_map, first_index, 0L, 4096L)
print(head(data.frame(first_pixels$a, first_pixels$b, first_pixels$n)))
cat("Zero-count pixels are absent from the file. Unobserved bins in the first block:",
    sum(diff(first_index$first_pixel[1:4097]) == 0), "\n")
first_map$close()
rm(first_pixels)

# 32b.2  Count contacts and both endpoint contributions separately ----------
# A diagonal pixel contributes twice to coverage, once to depth. Distances
# are in units of 5 kb. Near is <20 kb, mid is 20 kb through 2 Mb inclusive,
# and far is beyond 2 Mb on the same chromosome. Trans joins chromosomes.
summarize_map <- function(path, tp, sample_name) {
    map <- open_cooler(path)
    on.exit(map$close())
    index <- cooler_index(map, bin_bp)
    chrs <- index$chromosomes
    chrom_size <- setNames(index$lengths, chrs)
    mm10 <- setNames(sizes$bp, sizes$chrom)
    stopifnot(all(chrom_size[autosomes] == mm10[autosomes]))
    nbins <- length(index$first_pixel) - 1L
    starts <- cooler_values(map[["bins/start"]])
    coverage <- numeric(nbins * 4L)
    depth <- setNames(numeric(4L), categories)
    for (k in seq_along(chrs)) {
        chrom <- chrs[k]
        from <- index$offsets[k]
        to <- index$offsets[k + 1L]
        stopifnot(all(starts[(from + 1L):to] == seq(0, index$lengths[k] - 1, by = bin_bp)))
        if (chrom %in% autosomes) band <- matrix(0L, to - from, max_offset + 1L)
        for (lo in seq(from, to - 1L, by = chunk_bins)) {
            px <- read_pixels(map, index, lo, min(lo + chunk_bins, to))
            if (!length(px$n)) next
            distance <- px$b - px$a
            cis <- px$b < to
            range <- fcase(!cis, 4L, distance < 4L, 1L, distance <= 400L, 2L, default = 3L)
            # The row is the left endpoint and column d+1 is a distance d.
            if (chrom %in% autosomes) {
                use <- cis & distance <= max_offset
                band[cbind(px$a[use] - from + 1L, distance[use] + 1L)] <- px$n[use]
            }
            for (j in 1:4) depth[j] <- depth[j] + sum(px$n[range == j])
            # Index of one cell in an nbins by four matrix stored by column.
            for (endpoint in list(px$a, px$b)) {
                cell <- endpoint + 1L + nbins * (range - 1L)
                grouped <- rowsum(px$n, cell, reorder = FALSE)
                key <- as.integer(rownames(grouped))
                coverage[key] <- coverage[key] + grouped[, 1L]
            }
        }
        cat(tp, sample_name, chrom, "cumulative pairs", sum(depth), "\n")
        if (chrom %in% autosomes) {
            saveRDS(band, file.path(output, "maps", paste0(tp, "_", sample_name, "_", chrom, ".rds")))
        }
    }
    coverage <- matrix(coverage, ncol = 4L, dimnames = list(NULL, categories))
    stopifnot(sum(depth) == index$total, all(colSums(coverage) == 2 * depth))
    chrom_table <- data.table(chrom = rep(chrs, diff(index$offsets)), start = starts)
    bins <- cbind(chrom_table, as.data.table(coverage))[chrom %in% autosomes]
    saveRDS(bins, file.path(output, "maps", paste0(tp, "_", sample_name, "_coverage.rds")))
    data.table(age = tp, sample = sample_name, total = sum(depth), cis = sum(depth[1:3]),
               near = depth[1], mid = depth[2], far = depth[3], trans = depth[4],
               file = path, source = index$source)
}

# 32b.3  Check all libraries at both ages ------------------------------------
# Keep non-autosomal bins in depth and discard them from regional measurements.
# A full replay starts at the first source and writes each sample separately.
# For interrupted extractions the source rows can be restricted explicitly.
# A partial rerun only updates the per-sample outputs.
source_rows <- seq_len(nrow(sources))
depths <- list()
for (i in source_rows) {
    depths[[i]] <- summarize_map(sources$path[i], sources$age[i], sources$sample[i])
    print(depths[[i]])
    file <- paste0(sources$age[i], "_", sources$sample[i], "_depth.tsv")
    fwrite(depths[[i]], file.path(output, "maps", file), sep = "\t")
}
map_depth <- rbindlist(depths)
if (nrow(map_depth) == nrow(sources)) fwrite(map_depth, file.path(output, "map_depth.tsv"), sep = "\t")
cat("Saved contact matrices and per-bin depth in", output, "\n")
