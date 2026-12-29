# 38_gene_contacts/partner_models.R
# Prediction and residual partner comparisons at distinct 5 kb positions.
source("38_gene_contacts/contact_data.R")
source("38_gene_contacts/contact_statistics.R")
source("38_gene_contacts/ridge_transfer.R")
local_rna <- c("cov_c", "near_100_c", "near_500_c")
reference_granule <- c("P7_gc", "P14_gc", "adult_gc")
reference_other <- c("P7_other", "P14_other", "adult_other")
reference_ac <- c("ac10", "ac14", "ac20")
reference_sets <- c("all", "other", "same", "P13_other15", "P13_same15", "both_other15")

# Per-bin mutant minus control in batch 1 and batch 2. The all-donor
# version averages the sexes. The two separate fits keep each sex alone.
bin_changes <- function(grid, donors = "all", marks = c("T", "F", "H", "M")) {
    rates <- bin_chemistry(grid)
    records <- list()
    for (mark in marks) {
        x <- rates[[mark]]
        change <- x[, 5:8] - x[, 1:4]
        values <- switch(donors, all = (change[, 1:2] + change[, 3:4]) / 2,
                         female = change[, 1:2], male = change[, 3:4])
        colnames(values) <- paste0(mark, 1:2)
        records[[mark]] <- values
    }
    do.call(cbind, unname(records))
}

# For each nested model, regress the DNA change in each distinct training
# bin. Each observed DNA response contributes once during the fit, even
# when the bin enters thousands of later contact comparisons.
residual_profiles <- function(grid, data, responses, terms, complete, penalty = .02) {
    kept <- which(complete)
    observed <- responses[kept, , drop = FALSE]
    result <- copy(grid[, .(chrom, start, gene)])
    fits <- details <- list()
    for (name in names(terms)) {
        columns <- terms[[name]]
        stopifnot(!anyDuplicated(columns))
        if (!length(columns)) {
            measured <- observed
            q2 <- rep(NA_real_, ncol(observed))
        } else {
            x <- as.matrix(data[kept, ..columns])
            storage.mode(x) <- "double"
            model <- leave_chromosome_out(x, observed, grid$chrom[kept], penalty)
            measured <- model$residual
            q2 <- model$q2
            fits[[name]] <- model$models
        }
        full <- matrix(NA_real_, nrow(grid), ncol(responses))
        full[kept, ] <- measured
        labels <- paste0(name, "_", colnames(responses))
        result[, (labels) := as.data.table(full)]
        details[[name]] <- data.table(model = name, target = colnames(responses), bins = length(kept),
            q2 = unname(q2), terms = paste(columns, collapse = ","))
        cat(name, "prediction scores", round(q2, 4), "\n")
    }
    list(residuals = result, models = fits, summary = rbindlist(details), eligible = kept)
}

# Use residuals in the same crossed-batch comparisons as the raw marks.
# Return genomic intervals and the per-chromosome sufficient statistics.
residual_comparisons <- function(t, index, residuals, model, marks, selection) {
    values <- list()
    for (mark in marks) {
        x <- as.matrix(residuals[, paste0(model, "_", mark, 1:2), with = FALSE])
        values[[mark]] <- array(x[as.vector(index), ], c(nrow(t), 3L, 2L))
    }
    statistics <- rows <- list()
    for (group in names(selection)) {
        use <- selection[[group]]
        results <- comparison_metrics(t, values, use)
        statistics[[group]] <- results
        rows[[group]] <- comparison_rows(t, results, use, model, group)
    }
    table <- rbindlist(rows)
    setnames(table, "population", "model")
    list(table = table, statistics = statistics)
}
