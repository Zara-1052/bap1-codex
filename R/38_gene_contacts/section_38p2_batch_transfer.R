# 38_gene_contacts/section_38p2_batch_transfer.R
# What predicts a gene's average DNA change and what predicts local deviation?
# Unit  one gene mean or one bin residual, on a chromosome excluded from training
# Inputs  38f1 scale positions and measured predictors, 38g pool definitions
# Outputs  tables/scale_{terms.tsv,q2.tsv,blocks.tsv.gz}, batch_transfer/
# Working directory  research/R. Rscript 38_gene_contacts/section_38p2_batch_transfer.R

source("38_gene_contacts/scale_data.R")
source("38_gene_contacts/ridge_transfer.R")
source("38_gene_contacts/scale_models.R")
out <- gene_table_dir
folder <- file.path(out, "batch_transfer")
dir.create(folder, showWarnings = FALSE)
bins <- as.data.table(readRDS(file.path(out, "scale_input.rds")))
penalty <- .02
target_names <- unlist(lapply(c("T", "F", "H", "M"), paste0, 1:2))
other_batch <- c(2, 1, 4, 3, 6, 5, 8, 7)
basic <- c(geometry, early)
zhao <- c("ac10", "ac14", "ac20")
granule <- c("P7_gc", "P14_gc", "adult_gc")
other <- c("P7_other", "P14_other", "adult_other")
normal <- c(zhao, granule, other)
lab <- c("c_adult_ac", "c_adult_atac", "c_adult_ub")
changes <- c("d_adult_ac", "d_adult_atac", "RNA_diff")
standard <- c(normal, "RNA", lab)
extra <- list(external_ac = zhao, external_ac10 = "ac10", external_ac20 = "ac20",
    granule = granule, other = other, external = normal, lab_ac = "c_adult_ac", lab_RNA = "RNA",
    lab_ub = "c_adult_ub", normal = standard, normal_plus_U = c(standard, "d_adult_ub"),
    normal_plus_A = c(standard, changes), full = c(standard, changes, "d_adult_ub"))

# 38p.4  Keep the models explicit -----------------------------------------
# Shape and P12 DNA form the baseline. Each extra signal enters with its
# square, constructed before averaging by gene or removing a gene mean.
models <- c(list(shape = geometry, P12 = basic),
    lapply(extra, function(v) c(basic, v, paste0(v, "_sq"))))
terms <- data.table(set = names(models), features = vapply(models, paste, "", collapse = ","))
fwrite(terms, file.path(out, "scale_terms.tsv"), sep = "\t")
print(terms[set %in% c("shape", "external_ac20")])
fields <- sort(unique(unlist(models)), method = "radix")
for (key in fields[endsWith(fields, "_sq")]) {
    set(bins, j = key, value = bins[[sub("_sq$", "", key)]]^2)
}
bins[, row := .I]
high <- bins[RNA_c >= 50]
high <- high[gene %in% high[, .N, by = gene][N >= 6L, gene]]
populations <- list(all = bins, long = bins[bin_count >= 20L], high = high, strict = bins[rna_exact & names_match])

# 38p.5  Define nested comparisons on the same training and test rows -------
# Positive is an improvement over the first model. The A and U comparisons
# interchange the order of adding activity changes and H2AK119ub change.
cases <- rbind(data.table(before = "raw", after = names(models), test = names(models)),
    data.table(before = c("normal", "normal_plus_A", "normal_plus_U", "normal", "granule", "external_ac",
                          "lab_RNA", "external_ac10"),
               after = c("normal_plus_U", "full", "full", "normal_plus_A", "external", "external",
                         "lab_ac", "external_ac20"),
               test = c("U_first", "U_last", "A_last", "A_first", "extra_external", "extra_RNA",
                        "ac_over_RNA", "later_over_earlier")))
added <- c("granule", "other", "external_ac", "lab_RNA", "lab_ac", "external", "normal")
cases <- rbind(cases, data.table(before = "P12", after = added, test = paste0(added, "_added")))

# Aggregate squared errors by chromosome. A genomic interval omits one
# chromosome of predictions without refitting the remaining folds.
measure_transfer <- function(actual, predicted, chromosome, weights, labels, n_genes) {
    scatter <- scores <- list()
    for (j in seq_along(target_names)) {
        y <- actual[, j]
        totals <- function(v) as.vector(rowsum(weights * v, chromosome))
        baseline <- totals((y - weighted.mean(y, weights))^2)
        stopifnot(all(baseline > 0))
        losses <- lapply(predicted, function(v) totals((v[, j] - y)^2))
        losses$raw <- baseline
        for (k in seq_len(nrow(cases))) {
            before <- cases$before[k]
            after <- cases$after[k]
            gain <- losses[[before]] - losses[[after]]
            ratios <- c(sum(gain) / sum(baseline), (sum(gain) - gain) / (sum(baseline) - baseline))
            score <- genomic_interval(ratios)
            scores[[paste(j, k)]] <- cbind(labels, units = length(y), genes = n_genes,
                outcome = target_names[j], cases[k, .(test, before, after)], score = score[1], lo = score[2], hi = score[3])
        }
        for (key in names(losses)) {
            scatter[[paste(j, key)]] <- cbind(labels, outcome = target_names[j],
                data.table(predictor = key, chr = 1:19, sse = losses[[key]], sst = baseline))
        }
    }
    list(scores = rbindlist(scores), blocks = rbindlist(scatter))
}

# 38p.6  Learn on batch 2 and test on batch 1, and vice versa ----------------
# Each held-out chromosome also stays out of predictor scaling. A
# gene-level covariate cannot explain deviations from its own gene mean.
summaries <- block_sums <- checks <- list()
for (scope in names(populations)) {
    data <- populations[[scope]]
    group <- match(data$gene, unique(data$gene))
    n <- tabulate(group)
    stopifnot(min(n) >= 6L)
    measured <- as.matrix(data[, c(fields, target_names), with = FALSE])
    stopifnot(all(is.finite(measured)))
    averages <- rowsum(measured, group) / n
    deviations <- measured - averages[group, , drop = FALSE]
    chr <- data$cc[!duplicated(data$gene)]
    stopifnot(all(chr[group] == data$cc))
    for (level in c("between", "within")) for (weight in c("gene", "bin")) {
        if (level == "between") {
            values <- averages
            chromosome <- chr
            mass <- if (weight == "gene") rep(1, length(n)) else n
            unit <- unique(data$gene)
        } else {
            values <- deviations
            chromosome <- data$cc
            mass <- if (weight == "gene") 1 / n[group] else rep(1, nrow(data))
            unit <- data$row
        }
        predictors <- values[, fields]
        actual <- values[, target_names]
        fit <- transfer_predictions(predictors, models, actual[, other_batch], chromosome, mass, penalty)
        if (level == "within") stopifnot(max(abs(fit$predictions$granule - fit$predictions$P12)) < 1e-8)
        labels <- data.table(scope, level, weight)
        key <- paste(scope, level, weight, sep = "_")
        results <- measure_transfer(actual, fit$predictions, chromosome, mass, labels, length(n))
        summaries[[key]] <- results$scores
        block_sums[[key]] <- results$blocks
        checks[[key]] <- cbind(labels, fit$checks)
        saveRDS(list(labels = labels, unit = unit, chromosome = chromosome, mass = mass,
            actual = actual, trained_on = target_names[other_batch], predictions = fit$predictions,
            coefficients = fit$coefficients), file.path(folder, paste0(key, ".rds")))
        cat(key, nrow(actual), "held-out units and", length(n), "genes\n")
    }
}
scores <- rbindlist(summaries)
print(scores[scope == "all" & weight == "gene" & outcome == "T1" & test %in% c("P12", "granule_added", "external_ac_added")])
write_precise(scores, file.path(out, "scale_q2.tsv"))
write_precise(rbindlist(block_sums), file.path(out, "scale_blocks.tsv.gz"))
write_precise(rbindlist(checks), file.path(out, "scale_standardization.tsv"))
cat("Saved held-out predictions, squared-error sums and nested comparisons in", out, "\n")
