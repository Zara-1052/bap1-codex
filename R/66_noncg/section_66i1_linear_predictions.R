# 66_noncg/section_66i1_linear_predictions.R
# Does measured CA improve prediction of GST beyond matched sequence, CG and chromatin?
# Unit  one held-out tile, peak or gene, with all its chromosome withheld
# Inputs  66g2 predictor tables and the 66h supporting site definitions
# Outputs  66_noncg/tables/heldout_* and 66_noncg/predictions/*.parquet
# Working directory  research/R. Rscript 66_noncg/section_66i1_linear_predictions.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/prediction_inputs.R")
source("66_noncg/chromosome_prediction.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
predictions <- "66_noncg/predictions"
dir.create(predictions, showWarnings = FALSE)
panels <- strsplit(Sys.getenv("NONCG_FEATURES","tile,GST401,GSTbroad,K119ub,gene"),",",fixed=TRUE)[[1]]
stopifnot(all(panels %in% c("tile","GST401","GSTbroad","K119ub","gene")))

# 66i1.1  Start with only the observations common to both models ----------
# Rich includes sequence, CG density, coverage, seven mark contrasts
# and their paired levels. The added CA block includes change and level,
# both in percentage points and per kb. Compare within a fixed cohort.
print(prediction_models("emseq","primary")$rich_CA)
plan <- function(mark, method) {
    row <- function(kind, population = "all", outcome = "target", within = 0L)
        data.table(kind, population, outcome, within)
    cases <- rbind(row("coverage"), row("primary"))
    if (mark == "tile") {
        populations <- c("no_diff_GST","no_GST","genic","outside","midGC","lowCG","highCG","no_Ub_change")
        if (method == "emseq") populations <- c(populations,"EMbalanced")
        cases <- rbind(cases, row("primary",populations), row("primary",outcome = gst_targets[-1]),
              row("primary",within = c(100000L,1000000L)),row("motifs"))
        for (context in c("CA","CAC","CTC","CC")) {
            cases <- rbind(cases, row("reverse", c("all","no_GST"), paste(method,context,"diff",sep = "_")))
        }
    }
    if (mark %in% c("GST401","GSTbroad")) cases <- rbind(cases,row("coverage",outcome = gst_targets[1:5]))
    cases
}

# 66i1.2  Change one population or outcome without altering training folds
# Complete cases are defined across all predictors in the comparison
# family. Retain exclusion indices, coefficients and per-chromosome errors.
fit_comparison <- function(d, mark, method, task) {
    models <- prediction_models(method, task$kind)
    columns <- unique(c(unlist(models, use.names = FALSE),task$outcome))
    eligible <- prediction_eligible(d, mark, method)
    observed <- complete.cases(d[, ..columns])
    population <- comparison_population(d, task$population)
    index <- which(eligible & observed & population)
    if (task$within) {
        block <- d$chrom[index] * 1e6 + d$start[index] %/% task$within
        index <- index[duplicated(block) | duplicated(block, fromLast = TRUE)]
    }
    use <- unique(c(columns,"row","chrom","start","fold5"))
    selected <- d[index, ..use]
    forecast <- crossfit_genome(selected, models, task$outcome, task$within)
    keys <- data.table(feature = mark, outcome = task$outcome, method, kind = task$kind,
                         population = task$population, within_bp = task$within)
    main <- task$population == "all" && task$within == 0 && task$outcome == "target"
    results <- prediction_stats(forecast$y, forecast$predicted, selected$chrom, prediction_comparisons(task$kind), keys,
                                ranks = main)
    if (main && task$kind %in% c("primary","coverage")) {
        base <- d[index, .(chr,start,end,row,target,fold5)]
        values <- cbind(base, as.data.table(forecast$predicted))
        store_features(values, file.path(predictions,paste0(mark,"_",method,"_",task$kind,".parquet")))
    }
    details <- list(model = keys, rows = index, n_eligible = sum(eligible), n_complete = sum(eligible & observed),
          chromosome_size = results$size, fits = forecast$audit, errors = results$squared_errors, variance = results$omitted_variance)
    list(summary = results$summary, gain = results$gain, details = details)
}

# 66i1.3  The two GST peak sets use DiffBind Fold. Other panels predict the
# independently normalized log ratio. The reverse analysis asks how well
# GST predicts a non-CG shift when the remaining measurements are available.
for (mark in panels) {
    d <- predictor_panel(mark)
    cat(mark, nrow(d), "available windows before eligibility filtering\n")
    print(d[1, .(chr, start, end, nref, ncg, emseq_CA_min, emseq_CA_diff, adult_gst_log, target)])
    results <- list()
    for (method in pilot_methods) {
        tasks <- plan(mark, method)
        for (j in seq_len(nrow(tasks))) {
            label <- paste(method,j)
            z <- fit_comparison(d, mark, method, tasks[j])
            results[[label]] <- z
            print(z$summary[model %in% c("rich","rich_CA","rich_GST"),
                     .(feature,method,kind,population,outcome,within_bp,model,n,R2)])
            invisible(gc(FALSE))
        }
    }
    fit <- rbindlist(lapply(results,"[[","summary"))
    effects <- rbindlist(lapply(results,"[[","gain"))
    record <- list(keys = d[, .(chr,start,end,row,fold5)], fits = lapply(results,"[[","details"))
    saveRDS(record,file.path(predictions,paste0(mark,"_training.rds")))
    write_precise(fit, file.path(out, paste0("heldout_model_",mark,".tsv")))
    write_precise(effects, file.path(out, paste0("heldout_gain_",mark,".tsv")))
    cat("Saved", nrow(fit), "fits and", nrow(effects), "contrasts for", mark, "\n")
    rm(d, results, record)
    invisible(gc(FALSE))
}
