# 36_architecture/section_36l1_public_scores.R
# Does the same contact ratio change in healthy development and each perturbation?
# Unit  a measured megabase in a raw map, then one biological library or Dip-C pool
# Inputs  36a–b and 36k1 maps, 36g1 regional phenotypes and 36h1 matched pairs
# Outputs  36_architecture/tables/{public_*.tsv.gz,public_contrasts.tsv,
#          public_effects.tsv,public_profiles.rds}
# Working directory  research/R. Rscript 36_architecture/section_36l1_public_scores.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/partner_fit.R")
source("36_architecture/partner_density.R")
source("36_architecture/contrast_statistics.R")
setDTthreads(1L)
out <- "36_architecture/tables"
grid <- readRDS(file.path(out, "reference.rds"))
features <- readRDS(file.path(out, "regional_features.rds"))
regions <- features$regions
pairs <- readRDS(file.path(out, "window_matches.rds"))$matches$mid$pairs
lab <- features$libraries
chd4 <- fread(file.path(out, "chd4_samples_source.tsv"))$sample
labels <- c(external_maps, lab, chd4)
masks <- megabase_distances(regions)
gain <- match(pairs$gain_idx, regions$idx)
loss <- match(pairs$loss_idx, regions$idx)

# 36l1.1  Apply one partner definition to all three studies ----------------
# Include a contact only when both endpoints are in the common autosomal
# set. Same-bin contacts do not enter. Pooled Dip-C now weights contacts
# rather than giving nuclei equal weight in the atlas predictor.
profiles <- list()
for (label in labels) {
    map <- unpack_map(contact_counts(label), nrow(grid))
    scores <- density_scores(map, grid, grid$valid, masks)
    chosen <- scores[c("all","near","ultra","trans")]
    chosen$u10_near <- log2(scores$w_ultra / scores$w_near)
    chosen$u10_trans <- log2(scores$w_ultra / scores$w_trans)
    chosen$share <- 100 * scores$w_ultra
    stopifnot(all(is.finite(unlist(chosen))))
    if (label %in% lab) {
        stored <- features$lab$raw_all[, label]
        stopifnot(all(abs(stored - scores$all) <= 1e-8 * abs(stored)))
    }
    profiles[[label]] <- chosen
    cat(label, "mean long cis share", mean(chosen$share), "percent\n")
}

# 36l1.2  Compare the matched windows and two continuous predictors ---------
# The same-metric predictor is a P56−P14 contrast in raw pooled contacts.
# The CpGs predictor is a one-SD change in the earlier equal-cell profile.
external <- standardize_mb(features$axes$mature)
observations <- estimates <- tables <- list()
for (metric in names(profiles[[1L]])) {
    all <- vapply(profiles, function(sample) sample[[metric]], numeric(nrow(regions)))
    paired <- all[gain, ] - all[loss, ]
    tables[[metric]] <- cbind(data.table(idx = regions$idx), as.data.table(all))
    write_precise(tables[[metric]], file.path(out, paste0("public_", metric, ".tsv.gz")))
    observations[[metric]] <- data.table(metric, label = labels, gain = colMeans(all[gain, ]),
                 loss = colMeans(all[loss, ]), diff = colMeans(paired), per_sd = projection_slope(external, all))
    normal <- all[, "B56"] - all[, "B14"]
    for (study in c("lab","Chd4")) {
        ids <- if (study == "lab") lab else chd4
        contrasts <- if (study == "lab") four_groups else rbind(Chd4 = c(-1,1))
        y <- all[, ids]
        groups <- rep(seq_len(ncol(contrasts)), each = 3L)
        means <- vapply(split(seq_along(ids), groups), function(i) rowMeans(y[,i]), numeric(nrow(y)))
        scores <- list(same = normal, CpGs = external)
        for (contrast in rownames(contrasts)) {
            coefficients <- contrasts[contrast, ]
            effect <- drop(means %*% coefficients)
            for (axis in names(scores)) {
                predictor <- scores[[axis]]
                values <- projection_slope(predictor, y)
                fit <- welch_contrast(split(values, groups), coefficients)
                estimates[[length(estimates)+1L]] <- cbind(metric = metric, contrast = contrast,
                                predictor = axis, r = cor(predictor, effect), fit)
            }
            fit <- welch_contrast(split(colMeans(paired[, ids]), groups), coefficients)
            estimates[[length(estimates)+1L]] <- cbind(metric = metric, contrast = contrast,
                                            predictor = "matched", r = NA_real_, fit)
        }
    }
}
per_library <- rbindlist(observations)
print(per_library[metric == "u10_near" & label %in% c("B14","B56","F14","F56",lab)])
saveRDS(tables, file.path(out, "public_profiles.rds"))
write_precise(per_library, file.path(out, "public_contrasts.tsv"))
write_precise(rbindlist(estimates), file.path(out, "public_effects.tsv"))
cat("Saved common-support scores for", length(labels), "maps and pools in", out, "\n")
