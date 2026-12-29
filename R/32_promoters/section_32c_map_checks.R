# 32_promoters/section_32c_map_checks.R
# Are the two Hi-C storage formats interchangeable at the same anchors?
# Unit  one historical loop in one library, with an independent check per chromosome
# Inputs  30e historical rows from Juicer maps, 32b Cooler raw diagonals and chromosome sizes
# Outputs  tables/cooler_juicer{,_sample_identity,_pairs}.tsv[.gz]
# Working directory  research/R. Rscript 32_promoters/section_32c_map_checks.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
folder <- "32_promoters/tables"
map_dir <- file.path(folder, "maps")
sample_names <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
coordinates <- c("chr1", "start1", "end1", "chr2", "start2", "end2", "resolution")
bin_bp <- 5000L
stored_diagonals <- 416L

# 32c.1  Re-bin each native 3 by 3 square onto the 5 kb grid ----------------
# A native 25 kb bin contains five 5 kb rows. Use only complete squares
# fitting inside the saved band and above the diagonal. Keep zeroes.
count_square <- function(band, loops, kb) {
    ratio <- kb %/% 5L
    left <- loops$start1 %/% bin_bp
    right <- loops$start2 %/% bin_bp
    stopifnot(all(loops$start1 %% (ratio * bin_bp) == 0L), all(loops$start2 %% (ratio * bin_bp) == 0L))
    valid <- right - left >= 3L * ratio & right - left + 3L * ratio <= stored_diagonals &
             left >= ratio & right + 2L * ratio <= nrow(band)
    counts <- numeric(sum(valid))
    for (i in seq.int(-ratio, 2L * ratio - 1L)) for (j in seq.int(-ratio, 2L * ratio - 1L)) {
        a <- left[valid] + i
        b <- right[valid] + j
        counts <- counts + band[cbind(a + 1L, b - a + 1L)]
    }
    list(keep = valid, counts = counts)
}
adult <- fread("30_loops/tables/adult_refits.tsv.gz")[rule == "historical"]
chr8 <- adult[chr1 == "chr8" & resolution == 25000L]
first <- count_square(readRDS(file.path(map_dir, "adult_ctrl_M1_chr8.rds")), chr8, 25L)
print(head(data.table(Juicer = chr8$ctrl_M1[first$keep], Cooler = first$counts)))

# 32c.2  Compare integer sums before any per-library normalization ------------
rows <- list()
for (tp in c("P13", "adult")) {
    d <- if (tp == "adult") adult else fread("30_loops/tables/P13_refits.tsv.gz")[rule == "historical"]
    for (ch in paste0("chr", 1:19)) for (s in sample_names) {
        band <- readRDS(file.path(map_dir, paste0(tp, "_", s, "_", ch, ".rds")))
        for (kb in c(5L, 10L, 25L)) {
            window <- d[chr1 == ch & resolution == kb * 1000L]
            measured <- count_square(band, window, kb)
            rows[[paste(tp, ch, kb, s)]] <- data.table(age = tp, sample = s, chrom = ch, kb,
                cluster = window$cluster[measured$keep], juicer = window[[s]][measured$keep], cooler = measured$counts)
        }
    }
    cat(tp, "library comparisons complete\n")
}
pairs <- rbindlist(rows)
comparison <- pairs[, .(n = .N, same = sum(juicer == cooler), same_fraction = mean(juicer == cooler),
    correlation = cor(juicer, cooler), median_ratio = median((cooler + 1) / (juicer + 1)),
    mean_abs_difference = mean(abs(cooler - juicer))), by = .(age, sample, kb)]
print(comparison)

# 32c.3  Compare residuals to check that sample labels agree across maps ------
# Subtract a loop mean across all six libraries, then correlate the remaining
# variation between every pair of labels across the two formats.
identity <- list()
for (tp in c("P13", "adult")) for (k in c(5L, 10L, 25L)) {
    d <- pairs[age == tp & kb == k]
    stopifnot(!anyDuplicated(d, by = c("cluster", "sample")))
    juicer <- dcast(d, cluster ~ sample, value.var = "juicer")
    cooler <- dcast(d, cluster ~ sample, value.var = "cooler")
    centered <- function(x) {
        values <- log1p(as.matrix(x[, ..sample_names]))
        stopifnot(!anyNA(values))
        values - rowMeans(values)
    }
    stopifnot(identical(juicer$cluster, cooler$cluster))
    r <- cor(centered(juicer), centered(cooler))
    identity[[paste(tp, k)]] <- data.table(age = tp, kb = k, juicer = rep(sample_names, 6),
        cooler = rep(sample_names, each = 6L), r_after_subtracting_loop_means = as.vector(r))
}
id <- rbindlist(identity)
print(id[, .(min_r = min(r_after_subtracting_loop_means), max_r = max(r_after_subtracting_loop_means)),
         by = .(same_label = juicer == cooler)])
fwrite(pairs, file.path(folder, "cooler_juicer_pairs.tsv.gz"), sep = "\t")
fwrite(comparison, file.path(folder, "cooler_juicer.tsv"), sep = "\t")
fwrite(id, file.path(folder, "cooler_juicer_sample_identity.tsv"), sep = "\t")
cat("Saved raw count and sample identity checks to", folder, "\n")
