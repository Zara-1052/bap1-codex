# 37_nuclear/section_37y1_selected_contrasts.R
# Do different summaries preserve the enhancer, matched-window and long-gene effects?
# Unit  an independent library, with the same chromosome pairs or loci in each comparison
# Inputs  37d2 and 37e 100 kb map blocks, 36h1–2 paired regions and means,
#         19f external-panel weights and adult library means
# Outputs  37_nuclear/tables/review/{blocks,trans_samples,trans,matched_samples,
#          matched,long_samples,long,genes}.tsv
# Working directory  research/R
# Rscript 37_nuclear/section_37y1_selected_contrasts.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
nuclear <- "37_nuclear/tables"
architecture <- "36_architecture/tables"
long <- "19_long_genes/tables"
out <- file.path(nuclear, "review")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
samples <- fread(file.path(nuclear, "lab100_sources.tsv"))
cohort <- c("P13_ctrl", "P13_mut", "adult_ctrl", "adult_mut")
library_order <- paste0(rep(cohort, each = 3L), "_M", 1:3)

# 37y1.1  Count each unordered chromosome pair once -------------------------
# A global excess of enhancer contacts on either chromosome can raise the
# observed count. Its expected contribution under independent choice of
# endpoints is the product of the two marginal counts divided by the total.
stopifnot(identical(samples$sample, library_order), !anyDuplicated(samples$file),
    all(basename(dirname(samples$file)) == sub("_.*", "", samples$sample)),
    all(basename(samples$file) == paste0(sub("^[^_]+_", "", samples$sample), ".100kb.cool")))
block_counts <- function(sample_id) {
    stem <- file.path(nuclear, "network/lab100", sample_id)
    block <- readRDS(paste0(stem, "_blocks.rds"))
    stopifnot(identical(block$chrom, paste0("chr", 1:19)))
    enhancer <- match("enh", block$names)
    all <- match("all", block$names)
    pairs <- t(combn(19L, 2L))
    contact <- function(i, j) block$balanced[cbind(pairs, i, j)]
    counts <- data.table(sample = sample_id, u = pairs[, 1], v = pairs[, 2],
        observed = contact(enhancer, enhancer), to_enh = contact(all, enhancer),
        from_enh = contact(enhancer, all), total = contact(all, all))
    stopifnot(all(counts$total > 0))
    counts[, expected := to_enh * from_enh / total]
    counts
}
first <- block_counts(library_order[1L])
print(first[1L])
print(first[, .(observed = sum(observed), expected = sum(expected),
                preference = log2(sum(observed) / sum(expected)))])
blocks <- rbindlist(lapply(library_order, block_counts))
per_library <- blocks[, .(observed = sum(observed), expected = sum(expected)), by = sample]
per_library[, log2_preference := log2(observed / expected)]
stopifnot(identical(per_library$sample, library_order))

# 37y1.2  Carry library variation into five comparisons ---------------------
# Rows run from early control through adult mutant. Each assay has its
# own number of libraries. For a signed sum of group means, add squared
# weights times the separate group sampling variances and use Welch df.
weights <- rbind(early = c(-1,1,0,0), adult = c(0,0,-1,1),
    control_dev = c(-1,0,1,0), mutant_dev = c(0,-1,0,1), interaction = c(1,-1,-1,1))
library_contrasts <- function(values) {
    stopifnot(length(values) %% 4L == 0L, all(is.finite(values)))
    groups <- matrix(values, nrow = 4L, byrow = TRUE)
    reps <- ncol(groups)
    means <- rowMeans(groups)
    variance <- apply(groups, 1L, var) / reps
    estimate <- drop(weights %*% means)
    terms <- sweep(weights^2, 2L, variance, "*")
    se <- sqrt(rowSums(terms))
    df <- rowSums(terms)^2 * (reps - 1L) / rowSums(terms^2)
    half <- qt(.975, df) * se
    data.table(test = rownames(weights), n_per_group = reps, estimate, se, df,
               lo = estimate - half, hi = estimate + half)
}
trans <- library_contrasts(per_library$log2_preference)
trans[, percent := 100 * (2^estimate - 1)]
trans[, percent_lo := 100 * (2^lo - 1)]
trans[, percent_hi := 100 * (2^hi - 1)]
print(trans[, .(test, percent, percent_lo, percent_hi)])
write_precise(blocks, file.path(out, "blocks.tsv"))
write_precise(per_library, file.path(out, "trans_samples.tsv"))
write_precise(trans, file.path(out, "trans.tsv"))

# 37y1.3  Subtract the normal-loss regions from the normal-gain regions ----
# Here 'gain' and 'loss' describe a normal developmental change in partner
# CpG composition. The measurements on these same regions are P12 and
# adult DNA percentages, or P13 and adult PC1. Repeat the subtraction
# before contrasting genotype and age within each assay.
pairs <- fread(file.path(architecture, "matched.tsv.gz"))[form == "mid"]
stopifnot(nrow(pairs) == 213L, !anyDuplicated(pairs$gain_idx), !anyDuplicated(pairs$loss_idx))
print(pairs[1L, .(chrom, gain_idx, loss_idx, gain_center, loss_center)])
means <- fread(file.path(architecture, "matched_samples.tsv"))
selected <- means[match == "mid" & mode == "value" & assay %in% c("hmc", "mc", "pc")]
setorder(selected, assay, column)
selected[, difference := gain - loss]
selected[, early := grepl("P12|P13", track)]
selected[, mutant := grepl("mut", track)]
selected[, group := 2L * as.integer(!early) + as.integer(mutant)]
print(selected[assay == "hmc" & group == 0L])
matched <- selected[, {
    stopifnot(identical(column, seq_len(.N) - 1L), !anyDuplicated(track),
              identical(group, rep(0:3, each = .N / 4L)))
    library_contrasts(difference)
}, by = assay]
matched[, n_pairs := nrow(pairs)]
matched[, units := ifelse(assay == "pc", "PC1", "percentage points")]
print(matched[test == "interaction"])
write_precise(selected, file.path(out, "matched_samples.tsv"))
write_precise(matched, file.path(out, "matched.tsv"))

# 37y1.4  Ask the separate question about long genes -----------------------
# The entropy weights are positive for Brd4 and negative for Etv1 genes.
# 19f already averaged genes within each panel and library. Here genotype
# means of the within-library difference recover the unadjusted effect.
# Equal representation across nuisance groups is important for comparing
# this calculation with the adjusted result in 19f.
genes <- as.data.table(readRDS(file.path(long, "lab100_weights_unrounded.rds")))
active <- genes[external != 0, .(gid, name, panel, external)]
stopifnot(!anyDuplicated(active$gid), all((active$external > 0) == (active$panel == "Brd")),
          all(abs(abs(active[, sum(external), by = panel]$V1) - 1) < 1e-10))
print(active[, .(genes = .N, mass = sum(external)), by = panel])
long_means <- as.data.table(readRDS(file.path(long, "lab100_libraries_unrounded.rds")))
measures <- c("enh", "gene", "enh_gene", "mc", "hmc", "exons", "TE")
adult <- long_means[design == "external" & age == "adult" & metric %in% measures]
stopifnot(!anyDuplicated(adult, by = c("metric", "sample")), setequal(adult$metric, measures))
adult[, difference := group1 - group0]
long_change <- adult[, .(n_ctrl = sum(genotype == 0), n_mut = sum(genotype == 1),
    ctrl = mean(difference[genotype == 0]), mut = mean(difference[genotype == 1])), by = .(metric, units)]
long_change[, estimate := mut - ctrl]
long_change[, n1 := sum(active$external > 0)]
long_change[, n0 := sum(active$external < 0)]
print(long_change)
write_precise(active, file.path(out, "genes.tsv"))
write_precise(adult, file.path(out, "long_samples.tsv"))
write_precise(long_change, file.path(out, "long.tsv"))
cat("Saved individual and combined measurements in", out, "\n")
