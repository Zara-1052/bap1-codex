# 34_regional/rna_projection.R
# Both measurements used for a partial association are forecast on
# exactly the same held chromosome. A gene in a test chromosome cannot
# contribute either measured quantity to the corresponding training set.
source("34_regional/rna_inputs.R")
paired_residuals <- function(x, models, outcomes) {
    fields <- c(unname(outcomes),pc_change,ub_change)
    values <- as.matrix(x[, ..fields])
    sets <- list(RNA = models$RNA_all, baseRNA = models$base_RNA, historyRNA = models$history_RNA)
    comparisons <- residuals <- list()
    for (label in names(sets)) {
        terms <- setdiff(sets[[label]],c(pc_change,ub_change))
        predicted <- chromosome_predictions(x,list(after = terms),values,numerical_order = "release")$after
        r <- values - predicted
        residuals[[label]] <- r
        for (predictor in c(pc_change,ub_change)) {
            z <- r[,unname(outcomes)]
            comparisons[[paste(label,predictor)]] <- data.table(
                adjustment = label, x = predictor, outcome = names(outcomes), n = nrow(x),
                raw_rho = as.vector(cor(values[,predictor],values[,unname(outcomes)],method = "spearman")),
                residual_rho = as.vector(cor(r[,predictor],z,method = "spearman")),
                residual_r = as.vector(cor(r[,predictor],z)))
        }
    }
    list(table = rbindlist(comparisons), values = residuals)
}
rna_forecasts <- function(d, keep, label, models, tests) {
    x <- d[keep]
    if (label == "no_ATAC_remeasure_U") x[, adult_ub_response := ub_outside]
    targets <- rna_targets(label)
    fit <- regional_accuracy(x,targets,models,tests,numerical_order = "release")
    residuals <- paired_residuals(x,models,targets)
    list(metrics = fit$metrics, changes = fit$changes, errors = fit$errors,
         residual = residuals$table, values = residuals$values, predicted = fit$predicted)
}

# For the RNA decomposition the correlations use only nonconstant
# predictors. Distinguish measured zero fragments from a missing gene.
rna_correlations <- function(x) {
    terms <- c("cov_log","cov_change","wb_delta","wb_nearest","near_100_change","near_500_change",
               pc_change,ub_change,k36_change)
    fields <- c(unname(age_targets[c("fraction","total","hmc")]),pc_change)
    results <- list()
    for (field in terms) {
        if (uniqueN(x[[field]]) <= 1L) next
        rho <- cor(x[[field]],as.matrix(x[, ..fields]),method = "spearman")
        results[[field]] <- data.table(predictor = field,response = fields,n = nrow(x),rho = as.vector(rho))
    }
    rbindlist(results)
}
