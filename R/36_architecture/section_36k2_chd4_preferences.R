# 36_architecture/section_36k2_chd4_preferences.R
# Does loss of Chd4 at P22 affect the same normal granule trajectories?
# Unit  one P22 library and its scores across the 36c1 megabases
# Inputs  36k1 six contact maps, 36h1 primary pairs and 36g1 atlas changes
# Outputs  36_architecture/tables/{chd4_depth.tsv,chd4_samples.tsv,
#          chd4_summary.tsv,chd4_profiles.rds}
# Working directory  research/R. Rscript 36_architecture/section_36k2_chd4_preferences.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/contrast_statistics.R")
source("36_architecture/contact_range.R")
source("36_architecture/partner_density.R")
setDTthreads(1L)
out <- "36_architecture/tables"
source <- fread(file.path(out, "chd4_manifest.tsv"))
order <- fread(file.path(out, "chd4_samples_source.tsv"))$sample
features <- readRDS(file.path(out, "regional_features.rds"))
grid <- readRDS(file.path(out, "reference.rds"))
pairs <- readRDS(file.path(out, "window_matches.rds"))$matches$mid$pairs
regions <- features$regions
x <- standardize_mb(features$axes$mature)
masks <- megabase_distances(regions)
a <- match(pairs$gain_idx, regions$idx)
b <- match(pairs$loss_idx, regions$idx)

# 36k2.1  Quantify how much depth differs between biological libraries -----
# The 190 chromosome pairs within a library share one depth. Keep each
# mouse separate in the comparison. No genotype-specific pooling.
depth <- source[, .(autosomal = sum(pairs), cis = sum(pairs[chr1 == chr2]),
                    cis_fraction = sum(pairs[chr1 == chr2]) / sum(pairs)), keyby = .(library = sample)]
print(depth)
by_genotype <- split(depth, substr(depth$library, 1L, 2L))
omit <- vapply(by_genotype, function(d) d$library[which.min(d$autosomal)], "")
stopifnot(setequal(omit, c("wtRep1","koRep1")))
subsets <- list(all = order, omit_lowest = setdiff(order, omit))

# 36k2.2  Apply the same common-window partner and distance scores --------
# A paired contrast is gain minus loss. A separate per-SD slope uses
# every eligible location and the chronological P56−P14 predictor.
profiles <- sample_rows <- list()
for (id in depth$library) {
    packed <- contact_counts(id)
    stopifnot(sum(packed) == depth[library == id, autosomal])
    scores <- density_scores(unpack_map(packed, nrow(grid)), grid, grid$valid, masks)
    scores$log_cis <- log2(scores$w_ultra / scores$w_near)
    profiles[[id]] <- scores
    for (name in c("all","trans","ultra","near","log_cis")) {
        y <- scores[[name]]
        row <- data.table(measure = name, sample = id, paired_contrast = mean(y[a] - y[b]),
                          per_sd = projection_slope(x, y))
        sample_rows[[length(sample_rows)+1L]] <- row
    }
}
samples <- rbindlist(sample_rows)
print(samples[measure == "log_cis"])

# 36k2.3  Compare every library and repeat without the shallowest pair ----
# The P22 effect is Chd4 cKO minus control at one age. Do not read it
# as the Bap1 genotype-by-age contrast.
comparisons <- list()
for (name in sort(unique(samples$measure), method = "radix")) {
    rows <- samples[measure == name]
    for (metric in c("paired_contrast","per_sd")) for (subset in names(subsets)) {
        ids <- subsets[[subset]]
        values <- rows[[metric]][match(ids, rows$sample)]
        ctrl <- values[startsWith(ids, "wt")]
        ko <- values[startsWith(ids, "ko")]
        result <- welch_contrast(list(ctrl, ko), c(-1,1))
        comparisons[[length(comparisons)+1L]] <- cbind(measure = name, metric = metric,
                      subset = subset, control = mean(ctrl), mutant = mean(ko), result)
    }
}
summary <- rbindlist(comparisons)
print(summary[metric == "paired_contrast", .(measure, subset, estimate, lo, hi)])
saveRDS(list(idx = regions$idx, scores = profiles, subsets = subsets), file.path(out, "chd4_profiles.rds"))
write_precise(depth, file.path(out, "chd4_depth.tsv"))
write_precise(samples, file.path(out, "chd4_samples.tsv"))
write_precise(summary, file.path(out, "chd4_summary.tsv"))
cat("Saved individual P22 scores and both depth comparisons in", out, "\n")
