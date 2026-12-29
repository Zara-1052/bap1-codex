# 34_regional/section_34r2b_tree_scores.R
# Does allowing nonlinear prediction alter which measurements add information?
# Unit  one held-out 25 kb bin and the chromosome from which it came
# Inputs  34r1 design and all 140 test sets generated in 34r2a
# Outputs  34_regional/tables/rna_tree_{all,no_ATAC}.tsv,
#          rna_tree_gains_{all,no_ATAC}.tsv and rna_tree_errors.tsv
# Working directory  research/R. Rscript 34_regional/section_34r2b_tree_scores.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/rna_inputs.R")
out <- "34_regional/tables"
d <- rna_inputs(out)
design <- readRDS(file.path(out,"rna_adjust_design.rds"))
tests <- design$tests[model1 %in% tree_sets & model2 %in% tree_sets]

# 34r2b.1  Verify each locus was withheld once ----------------------------
# A complete forecast table includes all five folds and preserves
# observation order. A fold index alone cannot detect a changed cohort.
collect_forecast <- function(x, y, population, outcome, model) {
    index <- as.integer(sub("^chr","",x$chrom)) %% 5L
    predictions <- rep(NA_real_, nrow(x))
    for (held in 0:4) {
        id <- paste(population,outcome,model,paste0("fold",held),sep = "_")
        test <- readRDS(file.path(out,"tree",paste0(id,".rds")))
        rows <- index == held
        stopifnot(nrow(test) == sum(rows), identical(y[rows],test$observed))
        for (field in bed_keys) stopifnot(all(test[[field]] == x[[field]][rows]))
        predictions[rows] <- test$predicted
    }
    stopifnot(all(is.finite(predictions)))
    predictions
}

# 34r2b.2  Summarize the gain in Q² and resample intact chromosomes -------
# Each group of held-out chromosomes supplied one fit. The uncertainty
# calculation reweights its predictions without training additional models.
errors <- list()
for (population in c("all","no_ATAC")) {
    x <- d[design$eligible[[population]]]
    targets <- rna_targets(population)
    metrics <- gains <- list()
    for (outcome in c("fraction","total")) {
        y <- x[[targets[[outcome]]]]
        predictions <- data.table(chrom = x$chrom,start = x$start,y)
        for (model in tree_sets) {
            yhat <- collect_forecast(x,y,population,outcome,model)
            predictions[, (model) := yhat]
            metrics[[paste(outcome,model)]] <- data.table(cohort = population,outcome,model,n = nrow(x),
                q2 = prediction_q2(y,yhat),rho = cor(y,yhat,method = "spearman"))
        }
        stats <- compare_predictions(predictions,tests)
        gains[[outcome]] <- cbind(stats$changes,cohort = population,outcome = outcome)
        errors[[paste(population,outcome)]] <- cbind(stats$chromosomes,cohort = population,outcome = outcome)
    }
    results <- rbindlist(gains)
    print(results[outcome == "fraction", .(model1,model2,delta_q2,p025,p975,chrom_better)])
    write_precise(rbindlist(metrics),file.path(out,paste0("rna_tree_",population,".tsv")))
    write_precise(results,file.path(out,paste0("rna_tree_gains_",population,".tsv")))
}
write_precise(rbindlist(errors),file.path(out,"rna_tree_errors.tsv"))
cat("Saved nonlinear prediction and error comparisons in",out,"\n")
