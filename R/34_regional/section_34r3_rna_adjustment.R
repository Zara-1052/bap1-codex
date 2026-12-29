# 34_regional/section_34r3_rna_adjustment.R
# How much of the PC1 association remains after conditioning on nuclear RNA?
# Unit  a 25 kb bin on a chromosome excluded from both training sets
# Inputs  34r1 list of models, eligible coordinates and regional measurements
# Outputs  34_regional/tables/rna_adjust_{models,gains,residual,errors}.tsv,
#          rna_adjust_predictions.rds
# Working directory  research/R. Rscript 34_regional/section_34r3_rna_adjustment.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/rna_projection.R")
out <- "34_regional/tables"
d <- rna_inputs(out)
design <- readRDS(file.path(out,"rna_adjust_design.rds"))
eligible <- design$eligible
for (field in bed_keys) stopifnot(all(eligible[[field]] == d[[field]]))
groups <- setdiff(names(eligible),bed_keys)

# 34r3.1  Fit both orders of the PC1 and RNA comparison ------------------
# A smaller gain when RNA enters first would imply shared predictive
# information. It cannot distinguish transcription from processing,
# changes in cell mixture, or other joint effects of genotype.
fit <- rna_forecasts(d,eligible$all,"all",design$models,design$tests)
print(fit$changes[outcome == "fraction", .(model1,model2,delta_q2,p025,p975,chrom_better)])
# Partial association is a different quantity. Predict the two sides
# from the same controls, then correlate their held-out residuals.
print(fit$residual[outcome == "fraction" & x == pc_change])
print(cbind(eligible[1:3, ..bed_keys],
    as.data.table(fit$values$baseRNA[1:3,c("adult_fraction_response",pc_change)])))
saveRDS(list(key = d[, ..bed_keys], predicted = fit$predicted, residuals = fit$values),
        file.path(out,"rna_adjust_predictions.rds"))

# 34r3.2  Test low coverage, gene gaps, switching bins and masked CpGs ----
# Refit inside each restricted group. A missing RNA count does not show
# absence of transcription. Test it separately from the all-gene gap.
scores <- list(all = fit$metrics)
gains <- list(all = fit$changes)
errors <- list(all = fit$errors)
residuals <- list(all = fit$residual)
for (label in setdiff(groups,"all")) {
    cat(label,sum(eligible[[label]]),"bins\n")
    fit <- rna_forecasts(d,eligible[[label]],label,design$models,design$tests)
    scores[[label]] <- fit$metrics
    gains[[label]] <- fit$changes
    errors[[label]] <- fit$errors
    residuals[[label]] <- fit$residual
}
changes <- rbindlist(gains,idcol = "cohort")
print(changes[model1 == "base_RNA" & model2 == "base_RNA_P" & outcome == "fraction",
            .(cohort,n,delta_q2,p025,p975,chrom_better)])
write_precise(rbindlist(scores,idcol = "cohort"),file.path(out,"rna_adjust_models.tsv"))
write_precise(changes,file.path(out,"rna_adjust_gains.tsv"))
write_precise(rbindlist(errors,idcol = "cohort"),file.path(out,"rna_adjust_errors.tsv"))
write_precise(rbindlist(residuals,idcol = "cohort"),file.path(out,"rna_adjust_residual.tsv"))
cat("Saved held-chromosome scores and partial associations in",out,"\n")
