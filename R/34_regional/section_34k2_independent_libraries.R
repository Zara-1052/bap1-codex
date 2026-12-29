# 34_regional/section_34k2_independent_libraries.R
# Do the two associations survive when different samples define each term?
# Unit  one adult evoC library per grid cell, then one bin per independent split
# Inputs  34d–g library measurements, metadata and region estimates
# Outputs  34_regional/tables/axis_grid_{models,samples}.tsv, axis_stage.tsv,
#          axis_split_{models,ranks,chromosomes}.tsv and axis_split_fields.tsv
# Working directory  research/R. Rscript 34_regional/section_34k2_independent_libraries.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/axis_models.R")
out <- "34_regional/tables"
d <- regional_bins(out)
raw <- regional_libraries(d, out)
metadata <- fread(file.path(out, "multi25_metadata.tsv"), colClasses = c(batch = "character"))
grid <- axis_grid(d)
cat(nrow(d), "positions and", nrow(metadata), "library measurements\n")

# 34k2.1  Estimate variability among libraries, after fixing the regions --
# For the classified sum, compare the two upper corners first. Both have
# high H2AK119ub change. Only PC1 moves in opposite directions.
library_change <- function(ub_group, pc_group, endpoint) {
    take <- grid$uq == ub_group & grid$pq == pc_group
    samples <- metadata[stage == "adult" & mark == endpoint]
    x <- as.matrix(raw[take, samples$track, with = FALSE])
    stopifnot(all(is.finite(x)), ncol(x) == 8L)
    # Every bin contributes equally within each library. The uncertainty
    # comes from mutants versus controls at fixed sex and batch.
    observed <- 100 * colMeans(x)
    fit <- regional_model(observed, samples)
    setnames(fit, "contrast","mean_shift")
    stopifnot(abs(fit$mean_shift - mean(grid[[endpoint]][take])) < 1e-8)
    key <- data.table(U = ub_group, P = pc_group, measurement = endpoint, n = sum(take))
    list(model = cbind(key, fit),
         libraries = cbind(key, samples[, .(sample = track,batch,sex,condition)], mean = observed))
}
lower_pc <- library_change(5L, 1L, "total")
higher_pc <- library_change(5L, 5L, "total")
print(lower_pc$libraries)
print(rbind(lower_pc$model, higher_pc$model))
cells <- list()
for (u in 1:5) for (p in 1:5) for (endpoint in dna_marks) {
    cells[[paste(u,p,endpoint)]] <- library_change(u, p, endpoint)
}
fits <- rbindlist(lapply(cells, "[[", "model"))
libraries <- rbindlist(lapply(cells, "[[", "libraries"))
print(fits[U == 5L & P %in% c(1L,5L)])
write_precise(fits, file.path(out, "axis_grid_models.tsv"))
write_precise(libraries, file.path(out, "axis_grid_samples.tsv"))

# 34k2.2  Is an early map as informative as the adult map? ----------------
# P12 DNA and histones are paired with P13 Hi-C. Cross both PC1 ages
# with both stages of DNA. These are rank correlations across regions.
stage_tests <- list()
for (time in c("adult","P12")) {
    responses <- paste0(time, "_", dna_marks, "_response")
    changes <- as.matrix(d[, ..responses])
    colnames(changes) <- dna_marks
    terms <- c(PC1 = if (time == "adult") pc_change else "P13_change",
               H2AK119ub = paste0(time, "_ub_response"),
               "early PC1" = "P13_change", "adult PC1" = pc_change)
    for (term in names(terms)) {
        correlation <- cor(d[[terms[[term]]]], changes, method = "spearman")
        stage_tests[[paste(time,term)]] <- data.table(outcome_stage = time, predictor = term, bins = nrow(d),
                                                     as.data.table(correlation))
    }
}
stage_results <- rbindlist(stage_tests)
print(stage_results)
write_precise(stage_results, file.path(out, "axis_stage.tsv"))

# 34k2.3  Separate baseline, test samples and map replicates --------------
# A batch-specific DNA change uses baseline DNA from the opposite batch
# plus P12. Select alternating H2AK119ub and H3K36me2 libraries in 34f,
# then evaluate every matched Hi-C pair. Splits reuse samples, so the
# range describes sensitivity to composition of the comparison.
comparisons <- model_pairs(c("P","U"), c("both","both"))
scores <- ranks <- errors <- variables <- list()
for (batch in 1:2) {
    targets <- setNames(paste0("adult_", dna_marks, "_batch", batch), dna_marks)
    baseline <- c(adjust_fields, paste0("adult_", c("total","fraction"), "_control", 3L - batch),
                  "P12_fraction_baseline","P12_total_baseline")
    for (half in 0:1) for (pair in 1:3) {
        u <- paste0("adult_ub_half", half)
        p <- paste0("adult_lib", pair - 1L)
        common <- c(baseline, paste0("adult_k36me2_half", half))
        models <- list(common = common, U = c(common,u), P = c(common,p), both = c(common,u,p))
        columns <- data.table(batch, u_half = half, pc_pair = pair)
        id <- paste(batch, half, pair)
        variables[[id]] <- cbind(columns, field = models$both)
        fit <- regional_accuracy(d, targets, models, comparisons, numerical_order = "release")
        scores[[id]] <- cbind(fit$changes, columns)
        errors[[id]] <- cbind(fit$errors, columns)
        correlation <- cor(as.matrix(d[, c(u,p), with = FALSE]),
                           as.matrix(d[, unname(targets), with = FALSE]), method = "spearman")
        colnames(correlation) <- dna_marks
        ranks[[id]] <- cbind(columns, measurement = c("U","P"), bins = nrow(d), as.data.table(correlation))
        cat("DNA batch", batch, "histone half", half, "Hi-C pair", pair, "\n")
    }
}
gains <- rbindlist(scores)
print(gains[, .(average = mean(delta_q2), min = min(delta_q2), max = max(delta_q2)), by = .(model1, outcome)])
write_precise(gains, file.path(out, "axis_split_models.tsv"))
write_precise(rbindlist(ranks), file.path(out, "axis_split_ranks.tsv"))
write_precise(rbindlist(errors), file.path(out, "axis_split_chromosomes.tsv"))
fwrite(rbindlist(variables), file.path(out, "axis_split_fields.tsv"), sep = "\t")
cat("Saved library, age and split comparisons in", out, "\n")
