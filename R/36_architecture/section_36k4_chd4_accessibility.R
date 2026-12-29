# 36_architecture/section_36k4_chd4_accessibility.R
# Where do Chd4-dependent accessibility changes align with the Bap1 phenotype?
# Unit  a DNaseI peak, then a supported 1 Mb region across assays
# Inputs  GSE138822 DiffBind table, 33a 25 kb mask, 36g1 measures, 36k3 Chd4 profiles
# Outputs  36_architecture/tables/{chd4_dnase_regions.tsv,chd4_dnase_effects.tsv,
#          chd4_dnase_peaks.tsv.gz,chd4_dnase.rds,chd4_dnase_samples.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36k4_chd4_accessibility.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("36_architecture/megabases.R")
source("32_promoters/region_marks.R")
setDTthreads(1L)
out <- "36_architecture/tables"
archive <- file.path(Sys.getenv("WORKROOT", "/data2/codex/work"), "retained/architecture")
file <- file.path(archive, "GSE138822_chd4DhsDiffBindDeSeq2ReportAll.txt.gz")
features <- readRDS(file.path(out, "regional_features.rds"))
other <- readRDS(file.path(out, "chd4_changes.rds"))
d <- features$regions
grid <- readRDS(file.path(out, "grid.rds"))
bins <- readRDS("33_compartments/tables/pc1_bins.rds")
sets <- data.table(method = c("mean","median","mean"), min_n = c(10L,10L,30L))

# 36k4.1  Resolve the direction of the deposited contrast -----------------
# DiffBind uses inclusive starts. Convert to half-open coordinates before
# assigning by peak midpoint. Positive delta means mutant minus control,
# opposite to the sign of Fold. No FDR filter is used for the regional mean.
records <- readLines(gzfile(file.path(archive, "chd4.soft.gz")), warn = FALSE)
begins <- grep("^\\^SAMPLE = ", records)
ends <- c(begins[-1L]-1L, length(records))
libraries <- rbindlist(lapply(seq_along(begins), function(i) {
    text <- records[begins[i]:ends[i]]
    if (!any(grepl("^!Sample_title = DNaseI", text))) return(NULL)
    stopifnot(any(grepl("developmental stage: P22", text, fixed = TRUE)))
    data.table(accession = sub("^.* = ", "", text[1L]),
       label = sub("^!Sample_title = ", "", grep("^!Sample_title", text, value = TRUE)),
       genotype = sub("^.*genotype/variation: ", "", grep("genotype/variation: ", text, value = TRUE)))
}))
print(libraries)
stopifnot(nrow(libraries) == 4L)
pandas <- reticulate::import("pandas", convert = FALSE)
peaks <- as.data.table(reticulate::py_to_r(pandas$read_csv(file, sep = " ")))
setnames(peaks, "seqnames", "chrom")
stopifnot(all(peaks$end - peaks$start + 1L == peaks$width))
error <- max(abs(peaks$Conc_wt - peaks$Conc_ko - peaks$Fold))
stopifnot(error < .016)
cat(nrow(peaks), "peaks, maximum discrepancy after printed rounding", error, "\n")
peaks[, `:=`(peak = .I, mid = as.integer((start - 1L + end) %/% 2L), delta = -Fold)]
peaks[, bin_start := mid %/% 25000L * 25000L]
peaks[chrom %in% autosomes, idx := megabase_index(chrom, mid, grid)]
clean <- bins[clean == TRUE, .(chrom, bin_start = start)]
stopifnot(!anyDuplicated(clean))
usable <- !is.na(clean[peaks, on = .(chrom, bin_start), which = TRUE])
peaks[, `:=`(clean = usable, selected = usable & idx %in% d$idx)]
print(peaks[, .N, by = .(clean, selected)])

# 36k4.2  Equal weight per peak inside each supported megabase ------------
# A window with no peak receives a missing value. Keep the mean, median
# and average baseline concentration for each comparison.
selected <- peaks[selected == TRUE]
index <- match(selected$idx, d$idx)
k <- order(index, method = "radix")
n <- tabulate(index, nrow(d))
sums <- group_totals(index[k], as.matrix(selected[k, .(delta, Conc)]), nrow(d))
means <- sums / ifelse(n > 0L, n, NA_real_)
medians <- selected[, .(middle = median(delta)), by = idx]
regional <- data.table(idx = d$idx, n = ifelse(n > 0L, n, NA_integer_), mean = means[, "delta"],
          median = medians$middle[match(d$idx, medians$idx)], base = means[, "Conc"])
print(summary(regional$n))
write_precise(libraries, file.path(out, "chd4_dnase_samples.tsv"))
write_precise(peaks, file.path(out, "chd4_dnase_peaks.tsv.gz"))
write_precise(regional, file.path(out, "chd4_dnase_regions.tsv"))

# 36k4.3  Compare eligible assays on exactly the same positions ------------
# Standardize the DNaseI response over the supported cases for each
# assay. The adjusted fit holds sequence, average architecture, temporal
# changes, number of peaks and their mean concentration constant.
assays <- c("mc","hmc","total","fraction","RNA_sum","RNA_gene","ub","ac","me3","atac",
            "pc","raw_all","u10_near","u10_trans","transAB")
groups <- setNames(lapply(assays, function(k) all_groups(features,k)), assays)
chd4_groups <- function(x) list(x[, 1:3], x[, 4:6])
groups$Chd4_range <- chd4_groups(other$measurements$u10_near)
groups$Chd4_color <- chd4_groups(other$measurements$raw_all)
baseline <- profile_covariates(d)$base
normal <- as.matrix(features$axes[, .(neonatal, early, late, aged)])
results <- supports <- list()
for (i in seq_len(nrow(sets))) for (assay in names(groups)) {
    group <- groups[[assay]]
    use <- which(regional$n >= sets$min_n[i] & complete.cases(do.call(cbind, group)))
    supports[[paste(sets$method[i], sets$min_n[i], assay)]] <- d$idx[use]
    measured <- lapply(group, function(x) x[use, , drop = FALSE])
    x <- standardize_mb(regional[[sets$method[i]]][use])
    control <- cbind(log(regional$n[use]), regional$base[use], baseline[use, ], normal[use, ])
    adjustments <- list(none = NULL, adjust = control)
    for (name in names(adjustments)) {
        fit <- assay_projection(x, measured, d$chrom[use], adjustments[[name]])
        estimates <- fit$results[, !"rho"]
        if (length(group) == 2L) estimates[, contrast := "genotype"] else estimates[, contrast := early_label(contrast)]
        results[[length(results) + 1L]] <- cbind(sets[i], assay = assay, cov = name, estimates)
    }
}
summary <- rbindlist(results)
print(summary[method == "mean" & min_n == 10 & cov == "adjust" & contrast %in% c("adult","genotype"),
              .(assay, contrast, bins, estimate, lo, hi, r)])
saveRDS(list(regional = regional, eligible = supports), file.path(out, "chd4_dnase.rds"))
write_precise(summary, file.path(out, "chd4_dnase_effects.tsv"))
cat("Saved", nrow(summary), "DNaseI associations in", out, "\n")
