# 35_partners/partner_prediction.R
# Estimate the incremental value of contact direction with chromosome
# holdouts. Every comparison starts from the same observed neighbors.
source("35_partners/equal_distances.R")
source("34_regional/age_fields.R")
partner_models <- function(local,fields) {
    geometry <- paste(rep(c("n","strength","heterogeneity"),length(bands)),
                      rep(names(bands),each = 3L),sep = "_")
    names_for <- function(kind) {
        paste(kind,rep(fields,each = length(bands)),rep(names(bands),length(fields)),sep = "_")
    }
    baseline <- c(local,geometry,names_for("eq"))
    models <- list(linear = baseline,contact = c(baseline,names_for("contact")),
                   shift = c(baseline,names_for("shift")),null = c(baseline,names_for("null")))
    comparisons <- model_pairs(c("linear","linear","linear","shift","null"),
                               c("contact","shift","null","contact","contact"))
    list(models = models,comparisons = comparisons,
         measure = c(names_for("contact"),names_for("shift"),names_for("null")))
}

partner_forecasts <- function(d,z,local,fields,outcomes,analysis) {
    design <- partner_models(local,fields)
    variables <- unique(unlist(design$models,use.names = FALSE))
    neighbors <- setdiff(variables,local)
    stopifnot(!any(outcomes %in% variables),all(d$chrom == z$chrom),all(d$start == z$start))
    x <- cbind(d[,c("chrom",local),with = FALSE],z[, ..neighbors])
    y <- as.matrix(d[, ..outcomes])
    estimates <- chromosome_predictions(x,design$models,y,numerical_order = "release")
    draws <- chromosome_draws(d$chrom,n = 1500L,seed = 22119L)
    metrics <- comparisons <- shifts <- errors <- list()
    for (j in seq_along(outcomes)) {
        name <- outcomes[j]
        result <- data.table(chrom = d$chrom,y = y[,j])
        for (model in names(estimates)) {
            prediction <- estimates[[model]][,j]
            result[, (model) := prediction]
            metrics[[paste(name,model)]] <- data.table(analysis,outcome = name,model,n = nrow(result),
                q2 = prediction_q2(result$y,prediction),rho = cor(result$y,prediction,method = "spearman"))
        }
        change <- compare_predictions(result,design$comparisons,draws)
        comparisons[[name]] <- cbind(change$changes,analysis = analysis,outcome = name)
        errors[[name]] <- cbind(change$chromosomes,analysis = analysis,outcome = name)
        # A single contact term can correlate with the measured outcome
        # or with what remained after the equal-weight prediction.
        if (length(fields) == 1L) {
            difference <- result$y - result$linear
            value <- as.matrix(x[, design$measure,with = FALSE])
            shifts[[name]] <- data.table(analysis,outcome = name,predictor = design$measure,
                raw_rho = as.vector(cor(value,result$y,method = "spearman")),
                rho_after_linear = as.vector(cor(value,difference,method = "spearman")))
        }
    }
    list(models = rbindlist(metrics),gain = rbindlist(comparisons),errors = rbindlist(errors),
         corr = rbindlist(shifts),design = design,predicted = estimates,draws = draws)
}
