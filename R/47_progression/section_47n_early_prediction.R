# 47_progression/section_47n_early_prediction.R
# Does normal acetylation add predictive information before using any
# adult Bap1 outcome as a feature? Unit: a held-out gene.
# Inputs: 47l or 47l2 analytic gene table and 47m population definitions.
# Outputs: switch_forecast.tsv, forecast.rds and forecast_chr9.tsv
# under 47_progression/tables or rank_ties. Working directory: research/R
# Rscript 47_progression/section_47n_early_prediction.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("47_progression/held_genes.R")
source("47_progression/early_sets.R")
tables <- Sys.getenv("BAP1_ACTIVITY_TABLES","47_progression/tables")
genes <- readRDS(file.path(tables,"switch_genes.rds"))
sets <- early_sets(genes)
sequence <- c("log_length","density","P12_mean_coverage")
early <- c(sequence,"P12_mc_mean","P12_hmc_mean","P12_mc_common","P12_hmc_common")
external <- c("d4","d8","d14","wt_brd")
features <- list(start=sequence,start_ac=c(sequence,"d14"),early=early,early_ac=c(early,"d14"),
  early_normal=c(early,external),early_normal_histones=c(early,external,"P12_ub","P12_me3","P12_ac"))
outcomes <- c("adult_mc_common","adult_hmc_common","adult_total_common","adult_switch","adult_persist")

# 1. Train the early plus P20 model on 18 chromosomes. The chromosome
# 9 coefficients and held-out genes can be inspected together. Binary
# switch and persistence labels use the historical q-values.
selected <- genes[sets$P12_both,]
example <- held_predictions(selected[features$early_ac],selected[outcomes],selected$chrom)
print(example$models$chr9$slope)
ninth <- selected$chrom=="chr9"
pairs <- data.frame(selected[ninth,c("id","name","d14",outcomes)],
                    setNames(as.data.frame(example$pred[ninth,]),paste0("predicted_",outcomes)))
print(head(pairs))
write_precise(pairs,file.path(tables,"forecast_chr9.tsv"))

# 2. Compare six predictor sets without changing the held-out positions.
# Q-squared compares squared error with predicting the outcome mean.
# For the binary labels retain the ranking measure separately.
results <- fits <- list()
for (population in names(sets)) {
  g <- genes[sets[[population]],]
  if (nrow(g)<100) next
  for (name in names(features)) {
    columns <- features[[name]]
    fit <- held_predictions(g[columns],g[outcomes],g$chrom)
    label <- paste(population,name)
    rownames(fit$pred) <- g$id
    fits[[label]] <- fit
    scores <- lapply(outcomes,function(key) {
      comparison <- prediction_scores(g[[key]],fit$pred[,key],binary=key %in% outcomes[4:5])
      data.frame(population,model=name,columns=paste(columns,collapse=","),n=nrow(g),outcome=key,comparison)
    })
    results[[label]] <- bind_rows(scores)
  }
  cat(population,nrow(g),"genes scored\n")
}
forecast <- bind_rows(results)
print(filter(forecast,population=="P12_both",model %in% c("early","early_ac")) %>%
   dplyr::select(model,n,outcome,q2,rho,auc))
saveRDS(fits,file.path(tables,"forecast.rds"))
write_precise(forecast,file.path(tables,"switch_forecast.tsv"))
cat("Gene scores and per-chromosome fits in",tables,"\n")
