# 66_noncg/section_66l5_combined_holdouts.R
# Is a common-site CH change informative beyond historical chromatin profiles?
# Unit  a held-out autosomal GST interval with complete predictors
# Inputs  66l4 common-site predictors and 66q6 changes
# Outputs  tables/combined_{heldout,added}.tsv, predictions/combined.rds and
#          historical/combined_fixed_width.tsv
# Working directory  research/R. Rscript 66_noncg/section_66l5_combined_holdouts.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/chromosome_prediction.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
d <- readRDS(file.path(out,"GST401_inputs.rds"))
change <- readRDS(file.path(out,"legacy_predictors.rds"))$change
contexts <- c("CAC","CA","CC","CTC","CAother")
cg <- c("cg_mc_lfc","cg_hmc_lfc")
spec <- list(mc = "cg_mc_lfc",CG = cg,chrom = change$chrom,combined = c(change$chrom,cg))
pairs <- list()

# 66l5.1  Add one change or one density at a time. Use the same intervals
# in every fit so the prediction errors have the same denominator.
for (label in contexts) {
    for (unit in c("delta","dose")) {
        key <- if (unit == "delta") label else paste0(label,"_dose")
        spec[[key]] <- paste(label,unit,sep = "_")
        model <- paste0("with_",key)
        spec[[model]] <- c(spec$combined,spec[[key]])
        pairs[[key]] <- data.table(smaller = "combined",larger = model)
    }
}
spec$CH_group <- c("CA_delta","CAC_delta","CTC_delta","CC_delta")
spec$all <- c(spec$combined,spec$CH_group)
compare <- rbind(rbindlist(pairs),data.table(smaller = c("combined","CH_group","with_CA"),larger = "all"))
used <- unique(unlist(spec,use.names = FALSE))
selected <- which(complete.cases(d[,..used]))
sample <- d[selected]
print(sample[, .N,by = .(group,fold5)])
meta <- data.table(feature = "GST401",outcome = "Fold",method = "emseq_combined")

# 66l5.2  Reuse the held-out chromosome test in 66i
# Chromosome deletions assess variation in the test set at fixed fitted
# coefficients. The laboratory samples are the same across all folds.
fit <- crossfit_genome(sample,spec,"Fold")
results <- prediction_stats(fit$y,fit$predicted,sample$chrom,compare,meta,ranks = TRUE)
print(results$summary[model %in% c("combined","with_CAC","with_CTC","with_CC","with_CA","all")])
write_precise(results$summary,file.path(out,"combined_heldout.tsv"))
write_precise(results$gain,file.path(out,"combined_added.tsv"))
saveRDS(list(features = spec,keys = sample[,.(chr,start,end,row,fold5)],excluded = d$row[-selected],
             fits = fit$audit,errors = results$squared_errors),file.path("66_noncg/predictions","combined.rds"))

# 66l5.3  Quantify the unexecuted constant-width formula separately
# The first width check stopped before prediction. This calculation
# describes what using its fixed 401 bp denominator would have changed.
counterfactual <- copy(sample)
for (label in contexts) {
    z <- sample[[paste0(label,"_mut")]] - sample[[paste0(label,"_ctrl")]]
    counterfactual[, (paste0(label,"_dose")) := z*1000/401]
}
before <- crossfit_genome(counterfactual,spec,"Fold")
sensitivity <- prediction_stats(before$y,before$predicted,counterfactual$chrom,compare,meta,ranks = TRUE)
width <- merge(results$summary,sensitivity$summary,by = "model",suffixes = c("_true","_fixed"))
width[, R2_change := R2_true - R2_fixed]
print(width[endsWith(model,"dose"),.(model,R2_true,R2_fixed,R2_change)])
write_precise(width,"66_noncg/historical/combined_fixed_width.tsv")
cat("Saved held-out results and the constant-width sensitivity\n")
