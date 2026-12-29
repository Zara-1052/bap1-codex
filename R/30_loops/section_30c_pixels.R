# 30_loops/section_30c_pixels.R
# How many raw contacts fall around each candidate, before comparing genotypes?
# Unit  one mm10 loop at its native resolution in one of six libraries at each age
# Inputs  30b candidate tables and the 12 individual Juicer .hic files
# Outputs  30_loops/tables/*_observed.tsv.gz, *_center.tsv.gz, P13_chr8_VC.tsv.gz
# Working directory  research/R. Rscript 30_loops/section_30c_pixels.R
# The decoder needs the mariner R environment and the EC2 lab tree.

suppressPackageStartupMessages({
    library(strawr)
    library(data.table)
})
setDTthreads(1)
hic_root <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/GENOVA/hic")
output <- "30_loops/tables"
ages <- c("adult", "P13")
libraries <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
resolutions_kb <- c(25L, 10L, 5L)
autosomes <- paste0("chr", 1:19)
sample_files <- CJ(stage = ages, library = libraries)
sample_files[, file := file.path(hic_root, paste0(stage, "_reps"), paste0(library, ".hic"))]
if (!all(file.exists(sample_files$file))) stop("Missing ", sample_files[!file.exists(file), file][1])
sample_files[, normalizations := vapply(file, function(path) {
    stopifnot(all((1000L * resolutions_kb) %in% readHicBpResolutions(path)))
    paste(readHicNormTypes(path), collapse = ",")
}, character(1))]
print(sample_files)
fwrite(sample_files, file.path(output, "juicer_libraries.tsv"), sep = "\t")

# 30c.1  Locate the central pixel and its eight neighbours --------------------
# strawr decodes the sparse upper triangle. Absent pixels are zero. Each
# requested offset is measured at the map's native resolution. Do not pool
# fine-scale counts to emulate a larger resolution in this extraction.
window_counts <- function(px, loops, step, flank = 1L) {
    stopifnot(nrow(px) > 0L, all(px$x <= px$y), all(px$x %% step == 0L),
              all(px$y %% step == 0L), all(is.finite(px$counts)),
              all(loops$start2 - loops$start1 >= 2L * flank * step))
    # A bin number is below 50,000 for mm10 at these resolutions. Packing
    # two bin numbers into one double gives a unique exact integer join key.
    stopifnot(all(px$y < 50000 * step), all(px$x >= 0L))
    offsets <- expand.grid(left = (-flank):flank, right = (-flank):flank)
    left <- loops$start1 / step
    right <- loops$start2 / step
    requested <- outer(left, offsets$left, "+") * 50000 + outer(right, offsets$right, "+")
    present <- px$x %in% unique(outer(loops$start1, offsets$left * step, "+"))
    observed <- (px$x[present] / step) * 50000 + (px$y[present] / step)
    stopifnot(!anyDuplicated(observed))
    index <- match(requested, observed)
    values <- px$counts[present][index]
    values[is.na(index)] <- 0
    matrix(values, nrow = nrow(loops), ncol = nrow(offsets))
}

# 30c.2  Inspect a single candidate in the first chromosome 8 map -------------
first <- fread(file.path(output, "adult_candidates.tsv.gz"))
first <- first[chr1 == "chr8" & resolution == 25000L][1]
path <- sample_files[stage == "adult" & library == "ctrl_M1", file]
px <- straw("NONE", path, "chr8", "chr8", "BP", 25000L, matrix = "observed")
first_square <- matrix(window_counts(px, first, 25000L), 3, 3)
print(first)
print(first_square)
cat("3 by 3 count for ctrl_M1 =", sum(first_square), "\n")
stopifnot(sum(first_square) == sum(px$counts[abs(px$x - first$start1) <= 25000L &
                                           abs(px$y - first$start2) <= 25000L]))
rm(px)

# 30c.3  Extract every autosomal candidate, including later exclusions --------
# Each chromosome is decoded separately to keep peak memory bounded.
read_library <- function(d, path, step, normalization = "NONE", flank = 1L) {
    counts <- centers <- numeric(nrow(d))
    for (chrom in unique(d$chr1)) {
        rows <- which(d$chr1 == chrom)
        pixels <- straw(normalization, path, chrom, chrom, "BP", step, matrix = "observed")
        windows <- window_counts(pixels, d[rows], step, flank)
        counts[rows] <- rowSums(windows)
        centers[rows] <- windows[, (ncol(windows) + 1L) %/% 2L]
        if (chrom == "chr8") for (j in head(rows, 2L)) {
            in_square <- abs(pixels$x - d$start1[j]) <= flank * step &
                         abs(pixels$y - d$start2[j]) <= flank * step
            stopifnot(counts[j] == sum(pixels$counts[in_square]))
        }
        cat(normalization, basename(path), step, chrom, length(rows), sum(counts[rows]), "\n")
        rm(pixels)
    }
    if (normalization == "NONE") stopifnot(all(counts == round(counts)), all(counts >= 0))
    list(counts = counts, centers = centers)
}

vc_control <- list()
for (tp in ages) {
    candidates <- fread(file.path(output, paste0(tp, "_candidates.tsv.gz")))
    for (kb in resolutions_kb) {
        width <- kb * 1000L
        selected <- candidates[resolution == width & chr1 %in% autosomes]
        centers <- selected[, .(age, resolution, old_id)]
        early8 <- selected[chr1 == "chr8", .(age, resolution, old_id, chr1, start1, start2)]
        for (s in libraries) {
            path <- sample_files[stage == tp & library == s, file]
            raw <- read_library(selected, path, width)
            selected[, (s) := raw$counts]
            centers[, (s) := raw$centers]
            # P13 files carry VC vectors. Repeat the original 5 by 5
            # extraction on chr8 to check sample identity under the same scale.
            if (tp == "P13") {
                normalized <- read_library(early8, path, width, "VC", 2L)
                early8[, (s) := normalized$counts]
            }
        }
        if (tp == "P13") vc_control[[as.character(kb)]] <- early8
        prefix <- file.path(output, sprintf("%s_%dkb", tp, kb))
        fwrite(selected, paste0(prefix, "_observed.tsv.gz"), sep = "\t")
        fwrite(centers, paste0(prefix, "_center.tsv.gz"), sep = "\t")
        cat("Saved", prefix, "with", nrow(selected), "candidates\n")
    }
}
fwrite(rbindlist(vc_control), file.path(output, "P13_chr8_VC.tsv.gz"), sep = "\t")
# Preserve the fractional 5 by 5 control without decimal text rounding.
saveRDS(rbindlist(vc_control), file.path(output, "P13_chr8_VC.rds"))
