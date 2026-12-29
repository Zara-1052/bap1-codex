# 36_architecture/section_36l2_joint_trajectories.R
# Does normal contact distance explain more than partner CpG composition?
# Unit  a pair of joint regression coefficients in each biological library
# Inputs  36l1 pooled scores and 36g1 normal profiles and measured responses
# Outputs  36_architecture/tables/{joint.tsv,joint_profiles.tsv,joint_inputs.rds}
# Working directory  research/R. Rscript 36_architecture/section_36l2_joint_trajectories.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
d <- features$regions
public <- readRDS(file.path(out, "public_profiles.rds"))
density <- after_export(public$all)
distance <- after_export(public$u10_near)
chd4 <- fread(file.path(out, "chd4_samples_source.tsv"))$sample
age_groups <- list(B = c("B14","B56"), L = c("B14L","B56L"), H = c("B14H","B56H"), F = c("F14","F56"))
sources <- data.table(CpG_source = c("B","H","L","B","F","F"), range_source = c("B","L","H","F","B","F"))
stopifnot(identical(d$idx, density$idx), identical(d$idx, distance$idx))

# 36l2.1  Separate partner sequence from the allocation of distances ------
# The first predictor weights each nucleus equally. The second is a
# ratio of summed contact counts. Standardize before excluding regions
# where a molecular outcome is unavailable.
normal <- lapply(age_groups, function(labels) {
    first <- labels[1L]
    last <- labels[2L]
    cbind(CpG = standardize_mb(d[[paste0("raw_", last)]] - d[[paste0("raw_", first)]]),
          range = standardize_mb(distance[[last]] - distance[[first]]))
})
print(cor(normal$B))
print(head(cbind(d[, .(idx, chrom, center)], as.data.table(normal$B))))

# 36l2.2  Keep one observation per map or molecular library ---------------
# Compare the two perturbations using their own genotype groups. No
# animal pairing or agreement in the measurement ages is assumed.
assays <- c("pc","raw_all","u10_near","u10_trans","transAB","mc","hmc","total","fraction","ub","RNA_gene")
measures <- setNames(lapply(assays, function(key) all_groups(features,key)), assays)
chd4_groups <- function(values) {
    list(control = as.matrix(values[, chd4[1:3], with = FALSE]), mutant = as.matrix(values[, chd4[4:6], with = FALSE]))
}
measures$Chd4_range <- chd4_groups(distance)
measures$Chd4_color <- chd4_groups(density)
controls <- profile_covariates(d)[c("none","base","comp")]
results <- slopes <- list()
for (i in seq_len(nrow(sources))) {
    source <- sources[i]
    x <- cbind(CpG = normal[[source$CpG_source]][, "CpG"], range = normal[[source$range_source]][, "range"])
    for (model in names(controls)) for (assay in names(measures)) {
        groups <- measures[[assay]]
        y <- do.call(cbind, groups)
        membership <- rep(seq_along(groups), vapply(groups, ncol, 1L))
        observed <- complete.cases(y)
        adjustment <- if (model == "none") NULL else controls[[model]][observed, , drop = FALSE]
        predictors <- adjust_profile(x[observed, ], adjustment)
        response <- adjust_profile(y[observed, ], adjustment)
        means <- group_means(lapply(seq_along(groups), function(k) response[, membership == k]))
        contrasts <- if (length(groups) == 4L) four_groups else rbind(Chd4 = c(-1,1))
        beta <- qr.solve(predictors, response)

        # 36l2.3  Test each coefficient while holding the other fixed -----
        # Regress out the other predictor as an independent algebra check.
        # Chromosome variation conditions on those residuals.
        for (j in 1:2) {
            key <- cbind(source, adjustment = model, assay = assay, predictor = colnames(x)[j])
            partial <- adjust_profile(predictors[, j], predictors[, 3-j, drop = FALSE])
            stopifnot(max(abs(projection_slope(partial, response) - beta[j, ])) < 1e-7)
            samples <- split(beta[j, ], membership)
            estimate <- library_intervals(samples, contrasts)
            estimate[, contrast := early_label(contrast)]
            ci <- regional_slopes(d$chrom[observed], partial, means %*% t(contrasts))
            results[[length(results)+1L]] <- cbind(key, estimate, n = sum(observed),
                     sd_after_adjustment = population_sd(partial),
                     reference_r = cor(predictors[,1L], predictors[,2L]), ci)
            slopes[[length(slopes)+1L]] <- cbind(key, column = seq_len(ncol(response)) - 1L,
                                          estimate = beta[j, ], track = colnames(y))
        }
    }
    cat("CpG from", source$CpG_source, "and range from", source$range_source, "\n")
}
summary <- rbindlist(results)
print(summary[CpG_source == "B" & range_source == "B" & adjustment == "none" &
              assay %in% c("pc","u10_near","hmc") & contrast == "interaction",
             .(assay,predictor,n,reference_r,estimate,lo,hi)])
write_precise(summary, file.path(out, "joint.tsv"))
write_precise(rbindlist(slopes), file.path(out, "joint_profiles.tsv"))
saveRDS(list(idx = d$idx, normal = normal, assignments = sources), file.path(out, "joint_inputs.rds"))
cat("Saved", nrow(summary), "joint fits in", out, "\n")
