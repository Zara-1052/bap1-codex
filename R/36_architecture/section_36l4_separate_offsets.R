# 36_architecture/section_36l4_separate_offsets.R
# Which genomic offsets contribute to the association with 5hmCG?
# Unit  a regional ratio to contacts 3–9 Mb away, measured at two ages
# Inputs  36b4 pooled Dip-C, 36g1 effects, 36l1 public ratio
# Outputs  36_architecture/tables/{separation_values.tsv.gz,separation_effects.tsv,
#          separation_support.tsv,separation_counts.rds}
# Working directory  research/R. Rscript 36_architecture/section_36l4_separate_offsets.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("36_architecture/contact_range.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
grid <- readRDS(file.path(out, "grid.rds"))
ref <- after_export(readRDS(file.path(out, "public_profiles.rds"))$u10_near)
d <- features$regions
e <- features$effects
outcomes <- list(control_age_hmc = e$hmc$controlAge, hmc_interaction = e$hmc$interaction,
                 adult_hmc = e$hmc$adult, pc_interaction = e$pc$interaction, adult_pc = e$pc$adult,
                 control_age_pc = e$pc$controlAge)
sources <- list(B = c("B14","B56"), F = c("F14","F56"))
partners <- list(all = which(grid$aut), common = d$idx + 1L)
adjustments <- list(raw = NULL, adjusted = cbind(profile_covariates(d)$base, features$axes$mature))
terms <- c("self","adjacent","second","long")
models <- c(list(near_vs_long = "long_near", joint = terms), as.list(setNames(terms, terms)))

# 36l4.1  Change the comparison distance, preserving both endpoints -------
# A within-bin contact contributes twice here, once for each endpoint.
# A window can lack an eligible immediate neighbor on the common mask.
counts <- support <- results <- list()
changes <- data.table(idx = d$idx)
for (mask in names(partners)) {
    selected <- partners[[mask]]
    pos <- d$idx + 1L
    same <- outer(d$chrom, grid$chrom[selected], "==")
    distance <- abs(outer(d$center, grid$center[selected], "-")) / 1e6
    bands <- list(self = same & distance == 0, adjacent = same & distance == 1,
                 second = same & distance == 2, middle = same & distance >= 3 & distance < 10,
                 long = same & distance >= 10)
    for (source in names(sources)) {
        ratios <- list()
        for (age in sources[[source]]) {
            map <- unpack_map(contact_counts(age), nrow(grid))[pos, selected]
            totals <- lapply(bands, function(band) rowSums(map * band))
            totals$self <- 2 * totals$self
            stopifnot(min(totals$middle) > 0)
            denominator <- totals$adjacent + totals$second + totals$middle
            ratio <- data.table(long_near = log2(totals$long / denominator))
            if (mask == "common") stopifnot(max(abs(ratio$long_near - ref[[age]])) < 1e-8)
            for (term in terms) {
                values <- totals[[term]]
                relative <- ifelse(values > 0, log2(values / totals$middle), NA_real_)
                set(ratio, j = term, value = relative)
            }
            ratios[[age]] <- as.matrix(ratio)
            counts[[paste(mask, age)]] <- totals
        }
        change <- ratios[[2L]] - ratios[[1L]]
        supported <- complete.cases(change)
        support[[length(support)+1L]] <- data.table(source, partners = mask, n = sum(supported),
                             r = cor(change[,"long_near"],change[,"long"]))
        for (field in colnames(change)) set(changes, j = paste(mask, source, field, sep = "_"),
                                           value = change[, field])

        # 36l4.2  Compare one offset at a time with all offsets together --
        # Use the same measurement support for all model variants, even
        # if the tested subset needs fewer predictors.
        for (outcome in names(outcomes)) {
            y <- outcomes[[outcome]]
            ok <- supported & is.finite(y)
            for (adjustment in names(adjustments)) {
                Z <- if (adjustment == "raw") NULL else adjustments[[adjustment]][ok, ]
                response <- adjust_profile(y[ok], Z)
                for (model in names(models)) {
                    fields <- models[[model]]
                    x <- adjust_profile(standardize_mb(change[ok, fields, drop = FALSE]), Z)
                    beta <- qr.solve(x, response)
                    r2 <- 1 - sum((response - drop(x %*% beta))^2) / sum(response^2)
                    for (j in seq_along(fields)) {
                        others <- if (length(fields) > 1L) x[, -j, drop = FALSE] else NULL
                        partial <- adjust_profile(x[,j], others)
                        value <- adjust_profile(response, others)
                        row <- data.table(source, partners = mask, outcome, adjustment, model,
                                         term = fields[j], n = sum(ok), beta = beta[j], r = cor(partial,value), r2_model = r2)
                        results[[length(results)+1L]] <- row
                    }
                }
            }
        }
    }
}
summary <- rbindlist(results)
print(rbindlist(support))
print(summary[partners == "all" & outcome == "hmc_interaction" & source == "B" &
              adjustment == "adjusted", .(model, term, n, beta, r, r2_model)])
saveRDS(list(idx = d$idx, counts = counts), file.path(out, "separation_counts.rds"))
write_precise(changes, file.path(out, "separation_values.tsv.gz"))
write_precise(summary, file.path(out, "separation_effects.tsv"))
write_precise(rbindlist(support), file.path(out, "separation_support.tsv"))
cat("Saved", nrow(summary), "offset-specific comparisons in", out, "\n")
