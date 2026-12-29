# 37_nuclear/section_37s1_cell_state.R
# Do the activation rankings separate normal accessibility profiles at the same loci?
# Unit  one regulatory site and one age-by-sex atlas class in one reference library
# Inputs  37r1 atlas coordinates, 42a grouped counts, 42b/distance and 42c profiles
# Outputs  37_nuclear/tables/history_access_{sources.tsv,controls.tsv.gz},
#          history_context.rds and historical/broad_labels.rds
# Working directory  research/R. Rscript 37_nuclear/section_37s1_cell_state.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("shared/decimal_input.R")
source("37_nuclear/atlas_profiles.R")
source("37_nuclear/history_overlap.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
historical <- "37_nuclear/historical"
atlas <- "42_lineage/tables"
scores <- as.data.table(tsv_decimal(file.path(out, "normal_lineage_scores_10g.tsv.gz")))
anchors <- readRDS(file.path(atlas, "anchors.rds"))
samples <- fread(file.path(atlas, "samples.tsv"))
counts <- readRDS(file.path(atlas, "counts.rds"))
distance <- fread(file.path(atlas, "distance_check.tsv.gz"))
reference <- readRDS(file.path(atlas, "gc_cpm.rds"))
genome <- BSgenome.Mmusculus.UCSC.mm10::Mmusculus

# 37s1.1  Reconcile autosomal rows with the earlier, unfiltered atlas order
# CPM denominators come from all peaks of a library and class. Only after
# that division are the 1,001 bp study centers selected.
index <- scores$source_index + 1L
peak_rows <- anchors$order[index] + 1L
stopifnot(identical(samples$key_id, colnames(counts)), all(samples$access_counts == colSums(counts)),
          all(rownames(counts)[peak_rows] == anchors$peak[index]),
          all(scores$chrom == anchors$chrom[index]), all(scores$center == anchors$center[index]),
          all(distance$center[index] == scores$center), all(distance$strict[index]))
assignments <- profile_groups(samples)
print(assignments[state == "other_age_label", .(Dev_stage, Sex, Cell_type, n, access_counts)])
correct <- counts_per_million(assignments, counts, peak_rows)
write_precise(assignments, file.path(out, "history_cell_classes.tsv"))
write_precise(correct$sources, file.path(out, "history_access_sources.tsv"))
for (age in c("P07", "P14", "P63")) {
    for (sex in c("F", "M")) {
        mature <- assignments[Dev_stage == age & Sex == sex & state == "mature"]
        stopifnot(nrow(mature) == 1L)
        observed <- correct$values[[mature$profile]]
        control <- reference[[mature$key_id]][index]
        stopifnot(max(abs(observed - control)) < 1e-10)
    }
}

# 37s1.2  Explain the superseded pooled-label mismatch ----------------------
# The earlier P63 female aggregate included two nuclei assigned the P14
# mature marker. The corrected grouping excludes all off-age GC labels.
pooled <- counts_per_million(profile_groups(samples, exact_age = FALSE), counts, peak_rows)
write_precise(pooled$sources, file.path(historical, "history_access_sources_pooled.tsv"))
saveRDS(pooled$values, file.path(historical, "broad_labels.rds"))
delta <- rbindlist(lapply(intersect(names(correct$values), names(pooled$values)), function(field) {
    x <- correct$values[[field]]
    y <- pooled$values[[field]]
    fail <- abs(x - y) > 1e-7 * abs(y)
    data.table(profile = field, n = length(x), changed = sum(x != y), outside_initial_check = sum(fail),
               largest = max(abs(x - y)), maximum_relative = if (any(fail)) max(abs(x[fail] - y[fail]) / abs(y[fail])) else 0)
}))
print(delta[changed > 0])
write_precise(delta, file.path(historical, "cell_profile_changes.tsv"))

# 37s1.3  Count GC bases and CpG cytosines, including a possible right-edge C
# The GC window has 1,001 bases. The next base can complete a CpG dyad
# but must never enter the GC numerator.
context <- copy(scores)
# Preserve the exposed double-precision log2 kernel here. At 398 TSS
# distances its last bit affects the stopping iteration of a later fit.
context[, distance := history_log2(distance$distance_all[index])]
context[, c("GC", "nCG") := .(NA_integer_, NA_real_)]
for (ch in unique(context$chrom)) {
    i <- which(context$chrom == ch)
    first <- context$center[i] - 500L + 1L
    last <- first + 1000L
    sequence <- genome[[ch]]
    intervals <- Biostrings::Views(sequence, start = first, end = last)
    gc <- rowSums(Biostrings::letterFrequency(intervals, c("G", "C")))
    dyads <- Biostrings::Views(sequence, start = first, end = last + 1L)
    cpg <- Biostrings::vcountPattern("CG", dyads)
    context[i, c("GC", "nCG") := .(as.integer(gc), log2(1 + cpg))]
}
context[, c("base4", "base8", "base14") := .(log2(d4 + .05), log2(d8 + .05), log2(d14 + .05))]
context[, c("raw7", "raw60") := .(log2(Frank_P7 + .1), log2(Frank_P60 + .1))]
stopifnot(!anyNA(context))
full <- cbind(context[, .(chrom, center, source_index)], correct$values, context[, .(distance, nCG, GC)])
saveRDS(list(properties = context, access = correct$values), file.path(out, "history_context.rds"))
write_precise(full, file.path(out, "history_access_controls.tsv.gz"))
write_precise(full, file.path(out, "history_access_controls_10g.tsv.gz"), digits = 10L)
cat("Saved age-matched cell profiles, sequence covariates and the pooled-label diagnostic in", out, "\n")
