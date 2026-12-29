# 36_architecture/section_36e1_regional_dna.R
# Which CpGs and chromatin libraries contribute to each common megabase?
# Unit  one CpG dyad or one complete 25 kb signal bin, then a regional mean
# Inputs  01b common CpGs, 02a track catalog, 34d raw 25 kb assays, 36c1 grid
# Outputs  36_architecture/tables/{dna_histones.rds,regional_sites.rds,
#          low_coverage.tsv,dyad_checks.tsv,site_counts.tsv,empty_windows.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36e1_regional_dna.R

suppressPackageStartupMessages(library(data.table))
source("shared/measurements.R")
source("shared/precision.R")
source("32_promoters/region_marks.R")
source("36_architecture/megabases.R")
setDTthreads(1L)
out <- "36_architecture/tables"
grid <- readRDS(file.path(out, "reference.rds"))
regions <- grid[valid == TRUE, .(idx, chrom, center, n25)]
raw25 <- readRDS("34_regional/tables/multi25.rds")
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
samples <- fread("01_measurements/tables/evoc_samples.tsv", select = c("sample_id","stage","condition","batch","sex"))
marks <- c("ac","ub","me3","atac","k36me2","k36me3","ring")
check_centers <- c(chr5 = 132L, chr17 = 55L)

# 36e1.1  Regional protein and accessibility are means over equal bins -----
# Here the common grid applies only to source locations. Within them
# remove any 25 kb sub-bin excluded in chapter 33 before averaging.
clean <- raw25[clean == TRUE]
clean[, idx := megabase_index(chrom, start, grid)]
bins <- clean[idx %in% regions$idx]
bins[, row := match(idx, regions$idx)]
setorder(bins, row, start)
stopifnot(all(tabulate(bins$row, nrow(regions)) == regions$n25))
proteins <- tracks[role == "primary" & mark %in% marks,
                   .(track, stage, mark, condition, batch, replicate, unit = "log2 signal")]
ids <- proteins$track
amount <- group_totals(bins$row, as.matrix(bins[, ..ids]), nrow(regions))
signal <- amount / regions$n25
stopifnot(min(signal) > 0)
histone <- log2(signal)
print(proteins[, .N, by = .(stage, mark, condition)])

# 36e1.2  Count each shared CpG dyad once, regardless of sequencing depth -
# Locate a plus-strand reference C by its original row in 01b. A dyad must
# have both rates in every pool and an eligible enclosing 25 kb interval.
# A measured zero is a value. A missing denominator leaves NA.
samples[, condition := c(control = "ctrl", mutant = "mut")[condition]]
stopifnot(!anyNA(samples$condition))
names_dna <- as.vector(rbind(paste0(samples$sample_id, "_mc"), paste0(samples$sample_id, "_hmc")))
means <- matrix(NA_real_, nrow(regions), length(names_dna), dimnames = list(NULL, names_dna))
n_common <- integer(nrow(regions))
positions <- diagnostics <- coverage <- list()
for (ch in autosomes) {
    sites <- read_sites(ch)
    stopifnot(identical(dimnames(sites$milli)[[2]], samples$sample_id))
    panel <- bins[chrom == ch]
    in_bin <- match(sites$pos %/% 25000L, panel$start %/% 25000L)
    selected <- which(sites$common & !is.na(in_bin))
    index <- panel$row[in_bin[selected]]
    stopifnot(all(regions$idx[index] == megabase_index(rep(ch, length(selected)), sites$pos[selected], grid)))
    positions[[ch]] <- list(site_row = selected, idx = regions$idx[index])
    counts <- tabulate(index, nrow(regions))
    used <- which(counts > 0L)
    n_common[used] <- counts[used]
    for (mark in c("mc","hmc")) {
        values <- sites$milli[selected, , mark]
        # Stored values are thousandths. Divide the dyad mean by ten
        # to express each library in percentage points.
        fields <- paste0(samples$sample_id, "_", mark)
        means[used, fields] <- rowsum(values, index, reorder = TRUE) / counts[used] / 10
    }

    # Independently combine the original bin means with their counts.
    # Equal weighting of sub-bins would overrepresent sparse intervals.
    rows <- which(regions$chrom == ch)
    values25 <- as.matrix(panel[, ..names_dna])
    values25[panel$ncg == 0L, ] <- 0
    id <- match(panel$row, rows)
    n <- drop(group_totals(id, matrix(panel$ncg, ncol = 1), length(rows)))
    weighted <- group_totals(id, values25 * panel$ncg, length(rows))
    check <- weighted / ifelse(n > 0L, n, NA_real_) * 100
    err <- max(abs(check - means[rows, ]), na.rm = TRUE)
    stopifnot(all(n == counts[rows]), err < 1e-4)
    diagnostics[[ch]] <- data.table(chrom = ch, bins = length(n), sites = sum(n), max_abs_error_pp = err)
    cat(ch, length(selected), "dyads and maximum weighted discrepancy", err, "points\n")

    # 36e1.3  Investigate coverage around the historical failure ----------
    # Check 40 consecutive 100 kb intervals around each flagged location,
    # including every reference C, even those outside the chapter 33 mask.
    if (ch %in% names(check_centers)) {
        center <- check_centers[[ch]]
        starts <- (center * 10L + (-20L:19L)) * 100000L
        coverage[[ch]] <- rbindlist(lapply(starts, function(start) {
            here <- which(sites$pos >= start & sites$pos < start + 100000L)
            observed <- !is.na(sites$milli[here, , "mc"])
            data.table(chrom = ch, start, end = start + 100000L, n_ref = length(here),
                       n_common = sum(rowSums(observed) == nrow(samples)),
                       as.data.table(as.list(colSums(observed))))
        }))
    }
}
missing <- regions[n_common == 0L]
print(missing)
stopifnot(all(rowSums(is.na(means)) == ifelse(n_common > 0L, 0, ncol(means))))
write_precise(missing, file.path(out, "empty_windows.tsv"))
write_precise(rbindlist(coverage), file.path(out, "low_coverage.tsv"))
write_precise(rbindlist(diagnostics), file.path(out, "dyad_checks.tsv"))
write_precise(data.table(idx = regions$idx, n_common), file.path(out, "site_counts.tsv"))
saveRDS(positions, file.path(out, "regional_sites.rds"))

# 36e1.4  Keep the classified sum distinct from all modified CG ------------
# As in the regional study, total means 5mCG + 5hmCG. The share uses
# that sum after averaging sites. Chapter 38 also considers untyped calls.
dna <- as.data.table(means)
for (id in samples$sample_id) {
    methyl <- dna[[paste0(id, "_mc")]]
    hydroxyl <- dna[[paste0(id, "_hmc")]]
    sum_typed <- methyl + hydroxyl
    dna[, (paste0(id, "_total")) := sum_typed]
    dna[, (paste0(id, "_fraction")) := 100 * hydroxyl / sum_typed]
}
dna_meta <- rbindlist(lapply(c("mc","hmc","total","fraction"), function(label) {
    samples[, .(track = paste0(sample_id, "_", label), stage, mark = label, condition,
                batch = as.character(batch), unit = "percent", sample_id, sex)]
}))
metadata <- rbind(proteins, dna_meta, fill = TRUE)
measurements <- cbind(regions[, .(idx)], as.data.table(histone), dna)
saveRDS(list(coordinates = regions, bins = bins[, .(chrom, start, end, idx, ncg)],
             metadata = metadata, values = measurements, n_common = n_common),
        file.path(out, "dna_histones.rds"))
cat("Saved", sum(n_common), "dyads in", sum(n_common > 0), "supported megabases in", out, "\n")
