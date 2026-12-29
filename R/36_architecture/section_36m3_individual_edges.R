# 36_architecture/section_36m3_individual_edges.R
# How much of the normal partner rearrangement recurs in each genotype?
# Unit  a contact edge for the genomic projection, a library for uncertainty
# Inputs  36m2 chromosome-pair products, 36a1 and 36k1 library order
# Outputs  36_architecture/tables/{edge_effects.tsv,edge_projections.tsv,
#          edge_correlations.tsv,edge_prediction_axes.rds}
# Working directory  research/R. Rscript 36_architecture/section_36m3_individual_edges.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/contrast_statistics.R")
source("36_architecture/edge_algebra.R")
setDTthreads(1L)
out <- "36_architecture/tables"
lab <- fread(file.path(out, "libraries.tsv"))$id
chd4 <- fread(file.path(out, "chd4_samples_source.tsv"))$sample
channels <- c("near","ultra","trans")

# 36m3.1  Define the same reference vectors for each distance class -------
# A unit slope means the same change in excess contact as normal P56−P14
# in that direction. Correlation separately describes pattern agreement.
initial <- readRDS(file.path(out, "gram_near_raw.rds"))
basis <- profile_basis(initial$labels)
axes <- reference_axes(basis)
baseline <- basis[, "B14"] + basis[, "B56"]
non_granule <- basis[, c("Astm","Oligm","MLIm","PC2m")] - baseline / 2
controls <- list(plain = NULL, baseline = cbind(baseline), composition = cbind(baseline, non_granule))
bap1 <- group_basis(basis, lab)
other <- group_basis(basis, chd4)
effects <- bap1$means %*% t(four_groups)
effects <- cbind(effects, Chd4 = other$means[, 2L] - other$means[, 1L])
all_changes <- cbind(effects, do.call(cbind, axes))
print(all_changes[c("B14","B56",lab[1:3],lab[7:9]), c("mature","controlAge","interaction")])

# 36m3.2  Fit on all edges or omit every edge touching one chromosome -----
# Center separately in each mask. The alternate residuals also remove
# normal midpoint and then non-granule cell profiles. These adjustments
# condition the comparison on measured reference variation.
summaries <- values <- correlations <- list()
for (channel in channels) for (version in c("raw","balanced")) {
    data <- readRDS(file.path(out, paste0("gram_", channel, "_", version, ".rds")))
    stopifnot(identical(data$labels, initial$labels))
    n <- sum(data$gram[, length(data$labels) + 1L, length(data$labels) + 1L])
    for (model in names(controls)) {
        adjust <- controls[[model]]
        G <- profile_covariance(data$gram, adjust)
        leave_out <- lapply(1:19, function(ch) {
            included <- omit_chromosome(data$keys, ch)
            profile_covariance(data$gram[included, , , drop = FALSE], adjust)
        })
        available <- if (model == "plain") names(axes) else c("mature","F_age","lowXA","highXA")
        for (axis in available) {
            u <- axes[[axis]]
            variance <- drop(crossprod(u, G %*% u))
            projected <- drop(G %*% u) / variance
            key <- data.table(channel, version, model, axis)
            values[[length(values)+1L]] <- cbind(key, as.data.table(as.list(setNames(projected, data$labels))))
            permutations <- assignment_fractions(projected[match(lab, data$labels)])
            for (contrast in colnames(effects)) {
                chd <- contrast == "Chd4"
                groups <- if (chd) other else bap1
                weights <- if (chd) c(-1,1) else four_groups[contrast, ]
                scores <- lapply(groups$sample, function(z) drop(crossprod(z, projected)))
                fit <- welch_contrast(scores, weights)
                v <- effects[, contrast]
                covariance <- drop(crossprod(u, G %*% v))
                total <- drop(crossprod(v, G %*% v))
                # Subtract only the within-library sampling contribution.
                # This exploratory estimate can be negative.
                noise <- sum(mean_variance(groups, G) * weights^2)
                omissions <- vapply(leave_out, function(g) {
                    sum((g %*% u) * v) / sum((g %*% u) * u)
                }, 0)
                record <- data.table(contrast, pairs = n, x_sd = sqrt(variance), y_sd = sqrt(total),
                     r = covariance / sqrt(variance * total), signal = total - noise, aligned = covariance^2 / variance,
                     leave_chr_min = min(omissions), leave_chr_max = max(omissions), perm = unname(permutations[contrast]))
                summaries[[length(summaries)+1L]] <- cbind(fit, key, record)
            }
        }
        # 36m3.3  Retain agreement of every pair of genomic contrasts -----
        covariance <- crossprod(all_changes, G %*% all_changes)
        correlation <- cov2cor(covariance)
        keys <- colnames(all_changes)
        correlations[[length(correlations)+1L]] <- data.table(channel, version, model,
              x = rep(keys, each = length(keys)), y = rep(keys, length(keys)),
              r = c(t(correlation)), covariance = c(t(covariance)))
        cat(channel, version, model, n, "eligible pairs\n")
    }
}
summary <- rbindlist(summaries)
print(summary[axis == "mature" & model == "plain" & version == "raw",
              .(channel, contrast, estimate, lo, hi, r, leave_chr_min, leave_chr_max)])
write_precise(summary, file.path(out, "edge_effects.tsv"))
write_precise(rbindlist(values), file.path(out, "edge_projections.tsv"))
write_precise(rbindlist(correlations), file.path(out, "edge_correlations.tsv"))
saveRDS(list(contrasts = all_changes, controls = controls), file.path(out, "edge_prediction_axes.rds"))
cat("Saved", nrow(summary), "edge-level projections and covariances in", out, "\n")
