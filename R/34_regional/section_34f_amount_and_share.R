# 34_regional/section_34f_amount_and_share.R
# Can higher total modification coexist with a smaller 5hmCG share?
# Unit  a clean 25 kb bin with separate DNA pools and individual chromatin tracks
# Inputs  34d and 34e data, 01b CpG positions and 03a gene and peak intervals
# Outputs  34_regional/tables/axis25.rds, region_identity.tsv.gz, assay_medians.tsv
# Working directory  research/R. Rscript 34_regional/section_34f_amount_and_share.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/measurements.R")
source("shared/precision.R")
source("32_promoters/contact_intervals.R")
source("34_regional/regional_assays.R")
setDTthreads(1L)
out <- "34_regional/tables"
regions <- "03_regions/tables"
raw <- readRDS(file.path(out, "multi25.rds"))[clean == TRUE]
d <- readRDS(file.path(out, "multi25_effects.rds"))
setDT(d)
metadata <- fread(file.path(out, "multi25_metadata.tsv"), colClasses = c(batch = "character"))
np <- reticulate::import("numpy", convert = FALSE)
stopifnot(identical(d[, ..bed_keys], raw[, ..bed_keys]))

# 34f.1  Resolve the two contributions to the change in 5hmCG --------------
# Let T be 5mCG plus 5hmCG and f be 5hmCG/T. In the exact identity
# delta(T*f) = mean(f)*delta(T) + mean(T)*delta(f), the averages are
# across the two genotype means. The per-pool mean share is a separate
# response used below and need not equal this ratio of genotype means.
for (stage in c("adult", "P12")) {
    for (mark in dna_marks) {
        key <- paste(stage, mark, sep = "_")
        d[, (paste0(key, "_pooled")) := d[[paste0(key, "_baseline")]] + .5 * d[[paste0(key, "_response")]]]
    }
    total <- d[[paste0(stage, "_total_baseline")]]
    hydroxy <- d[[paste0(stage, "_hmc_baseline")]]
    delta_total <- d[[paste0(stage, "_total_response")]]
    delta_h <- d[[paste0(stage, "_hmc_response")]]
    delta_m <- d[[paste0(stage, "_mc_response")]]
    fraction_control <- hydroxy / total
    fraction_mutant <- (hydroxy + delta_h) / (total + delta_total)
    amount <- delta_total * (fraction_control + fraction_mutant) / 2
    composition <- (total + delta_total / 2) * (fraction_mutant - fraction_control)
    stopifnot(max(abs(delta_total - delta_h - delta_m), na.rm = TRUE) < 1e-10,
              max(abs(delta_h - amount - composition), na.rm = TRUE) < 1e-10)
    d[, (paste0(stage, c("_amount_term", "_composition_term"))) := list(amount, composition)]
}
print(d[which.max(adult_total_response), .(chrom, start, ncg, adult_total_response, adult_hmc_response,
                          adult_amount_term, adult_composition_term)])

# 34f.2  Keep log-signal, rank and split-replicate effects separately ------
# Normalize each library to its own median. The logarithm uses the same
# elementary kernel as the original calculation to preserve near ties.
medians <- list()
for (cohort in c("P12","adult")) {
    marks <- if (cohort == "adult") regional_marks else c("ub", "ac", "me3")
    for (label in marks) {
        group <- metadata[stage == cohort & mark == label]
        ctrl <- which(group$condition == "ctrl")
        mut <- which(group$condition == "mut")
        x <- as.matrix(raw[, group$track, with = FALSE])
        stopifnot(length(ctrl) == length(mut), length(ctrl) > 0)
        center <- apply(x, 2L, median)
        stopifnot(all(center > 0))
        prefix <- paste(cohort, label, sep = "_")
        medians[[prefix]] <- data.table(track = group$track, group = prefix, median = center)
        relative <- sweep(x, 2L, center, "/") + .1
        signal <- array_from_file(np$log2(np$array(relative)))
        stopifnot(max(abs(signal - log2(relative))) < 1e-12)
        diff <- replicate_means(signal[, mut]) - replicate_means(signal[, ctrl])
        pooled <- d[[paste0(prefix, "_baseline")]] + d[[paste0(prefix, "_response")]] / 2
        fields <- paste0(prefix, c("_logdiff", "_logmean", "_meanrank"))
        d[, (fields) := list(diff, replicate_means(signal), pooled)]
        if (label %in% c("ub","k36me2","me3")) {
            ranks <- column_ranks(x)
            for (part in 0:1) {
                use <- seq(1L + part, length(ctrl), by = 2L)
                change <- replicate_means(ranks[, mut[use], drop = FALSE]) -
                          replicate_means(ranks[, ctrl[use], drop = FALSE])
                d[, (paste0(prefix, "_half", part)) := change]
            }
        }
    }
    age <- if (cohort == "adult") "adult" else "P13"
    fields <- paste0(age, "_", rep(c("ctrl_M", "mut_M"), each = 3L), 1:3)
    scores <- as.matrix(raw[, ..fields])
    ranks <- column_ranks(scores)
    d[, (paste0(age, "_meanpc")) := replicate_means(scores)]
    d[, (paste0(age, "_rankdiff")) := replicate_means(ranks[, 4:6]) - replicate_means(ranks[, 1:3])]
    for (j in 1:3) d[, (paste0(age, "_lib", j - 1L)) := scores[, j + 3L] - scores[, j]]
}
write_precise(rbindlist(medians), file.path(out, "assay_medians.tsv"))

# 34f.3  Keep independent adult DNA batch summaries for partner comparisons
for (id in c("1", "2")) {
    for (label in dna_marks) {
        g <- metadata[stage == "adult" & batch == id & mark == label]
        ctrl <- g[condition == "ctrl", track]
        mut <- g[condition == "mut", track]
        stopifnot(length(ctrl) == 2L, length(mut) == 2L)
        wt <- rowMeans(raw[, ..ctrl])
        ko <- rowMeans(raw[, ..mut])
        d[, (paste0("adult_", label, "_batch", id)) := 100 * (ko - wt)]
        d[, (paste0("adult_", label, "_control", id)) := 100 * wt]
    }
}
for (label in dna_marks) {
    pattern <- paste0("adult_", label)
    avg <- (d[[paste0(pattern, "_batch1")]] + d[[paste0(pattern, "_batch2")]]) / 2
    stopifnot(max(abs(avg - d[[paste0(pattern, "_response")]]), na.rm = TRUE) < 1e-9)
}
context <- c("ntss","adult_H2AK119ub_fold","P12_H2AK119ub_fold","P12_H3K27me3_fold",
             "adult_H3K27me3_fold","P13_me3_bp","adult_me3_bp","P13_ac_bp","adult_ac_bp",
             "P13_ub_bp","adult_ub_bp","shared","never","me3_shared_bp")
d[, (context) := raw[, ..context]]

# 34f.4  Distinguish CpGs near active features from distant and intergenic CpGs
# Here "near" is within 2 kb of an island, ATAC interval or H3K27ac peak.
# A coding body includes every exon and intron inside the gene coordinates.
panels <- c("genes", "islands", "atac", "ac", "ub")
landmarks <- setNames(lapply(panels, function(name) {
    x <- fread(file.path(regions, paste0(name, ".tsv.gz")))
    if (name == "genes") x <- x[gene_type == "protein_coding"]
    x[, ..bed_keys]
}), panels)
for (name in panels) d[, (paste0(name, "_bp")) := coverage_bp(d, landmarks[[name]])]
extended <- rbindlist(landmarks[c("islands", "atac", "ac")])
extended[, c("start","end") := .(pmax(0L, start - 2000L), end + 2000L)]
nearby <- union_bed(extended)
membership <- function(pos, regions) {
    findInterval(pos, sort(regions$start)) > findInterval(pos, sort(regions$end))
}

# Compute the average mutant-minus-control fraction at each common
# cytosine, then average those signed changes within a bin. No read
# depth weighting enters this per-site comparison.
region_changes <- function(ch) {
    site <- read_sites(ch)
    pos <- site$pos[site$common]
    index <- pos %/% 25000L
    calls <- site$milli[site$common, 9:16, , drop = FALSE]
    ids <- dimnames(calls)[[2L]]
    stopifnot(all(grepl("ctrl", ids[1:4])), all(grepl("mut", ids[5:8])))
    near <- membership(pos, nearby[chrom == ch])
    genic <- membership(pos, landmarks$genes[chrom == ch])
    selected <- list(all = rep(TRUE, length(pos)), far = !near, near = near, distal = !near & !genic)
    delta <- cbind(mc = rowMeans(calls[, 5:8, 1]) - rowMeans(calls[, 1:4, 1]),
                   hmc = rowMeans(calls[, 5:8, 2]) - rowMeans(calls[, 1:4, 2]))
    result <- data.table(chrom = ch, start = (0:max(index)) * 25000L)
    for (group in names(selected)) {
        use <- selected[[group]]
        n <- tabulate(index[use] + 1L, nbins = nrow(result))
        sums <- rowsum(delta[use, ], index[use], reorder = FALSE)
        k <- as.integer(rownames(sums)) + 1L
        value <- matrix(NA_real_, nrow(result), 2L)
        value[k, ] <- sums / (n[k] * 10)
        result[, (paste(group, c("n","mc","hmc","total"), sep = "_")) :=
                      .(n, value[, 1], value[, 2], rowSums(value))]
    }
    cat(ch, length(pos), "CpGs,", sum(near), "near active intervals\n")
    result
}
local <- rbindlist(lapply(autosomes, region_changes))
existing_fields <- names(d)
d <- local[d, on = .(chrom, start)]
setcolorder(d, existing_fields)
stopifnot(all(fifelse(is.na(d$all_n), 0L, d$all_n) == d$ncg))
for (field in c("nref","ncg","genes_bp","islands_bp","atac_bp","ac_bp","ub_bp","ntss")) {
    d[, (paste0("log_", field)) := array_from_file(np$log1p(np$array(d[[field]])))]
}
d[, fraction_covered := ncg / pmax(nref, 1L)]
setcolorder(d, bed_keys)
comparison <- d[ncg >= 10, .(chrom, start, end, mc = adult_mc_response - all_mc,
                 hmc = adult_hmc_response - all_hmc, total = adult_total_response - all_total)]
print(comparison[, lapply(.SD, function(v) max(abs(v))), .SDcols = c("mc", "hmc", "total")])
stopifnot(max(abs(as.matrix(comparison[, .(mc, hmc, total)]))) < .00002)
write_precise(comparison, file.path(out, "region_identity.tsv.gz"))
saveRDS(d, file.path(out, "axis25.rds"))
print(d[, .(bins = .N, eligible = sum(ncg >= 10L), common = sum(ncg),
            near = sum(near_n), far = sum(far_n), distal = sum(distal_n))])
cat("Saved full regional covariates and DNA decompositions in", out, "\n")
