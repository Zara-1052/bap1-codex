# 68_response/section_68nb07_absolute_differences.R
# Is direction informative once the size of strand asymmetry is known?
# Unit: an additional coefficient or prediction increment within normal trajectories.
# Inputs: 68nb02 extended matrices and the restricted models in 68nb05–06.
# Outputs: tables/additional_{effects,predict}.tsv.gz, additional_condition.tsv and additional_fits.rds.
# Working directory: research/R
# Rscript 68_response/section_68nb07_absolute_differences.R

suppressPackageStartupMessages(library(dplyr))
source("68_response/held_out_predictions.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
data <- readRDS(response_file("additional","moments.rds"))
controls <- response_controls("primary","quality")
additions <- list(replicate=character(),magnitude=magnitude,specificity=added_terms)

# 1. These models followed inspection of the original signed effect.
# In each slope model include all added terms with the two signed
# exposures. For prediction they belong to the baseline. Only the
# two signed predictors can explain the incremental performance.
test_terms <- function(group) {
  panel <- panel_products(data,"primary",group)
  blocks <- with_omissions(panel$products)
  coefficients <- prediction <- conditions <- fits <- list()
  for (model in names(additions)) {
    extra <- additions[[model]]
    variables <- c(alignment,extra)
    fit <- fit_response(blocks,controls,variables)
    coefficients[[model]] <- data.frame(paired_response(fit$average,variables),group,model)
    conditions[[model]] <- data.frame(group,model,max_condition=fit$condition)
    projected <- lapply(panel$products,screen_prediction,controls=c(controls,extra),exposure=alignment)
    prediction[[model]] <- data.frame(prediction_report(projected),group,model)
    fits[[model]] <- list(slopes=fit$average,errors=projected)
  }
  cat(group,"additional predictors tested\n")
  list(effects=bind_rows(coefficients),scores=bind_rows(prediction),conditions=bind_rows(conditions),fits=fits)
}
results <- parallel::mclapply(response_sets,test_terms,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(response_sets[bad[1]]," ",results[[bad[1]]])
effects <- bind_rows(lapply(results,"[[","effects"))
scores <- bind_rows(lapply(results,"[[","scores"))
conditions <- bind_rows(lapply(results,"[[","conditions"))

# 2. Refitting without extra predictors should recover the original
# measured effects and predictions even from the larger matrices.
for (field in c("effects","predict")) {
  full <- if (field=="effects") effects else scores
  keys <- c("group","outcome",if (field=="effects") "variable" else "model_score")
  earlier <- read_response(paste0("phenotype_",field,".tsv.gz")) %>%
       filter(model=="quality",sample=="mean",version=="primary") %>% select(all_of(keys),prior=value)
  check <- full %>% filter(model=="replicate") %>% left_join(earlier,by=keys,relationship="one-to-one")
  stopifnot(nrow(check)==nrow(earlier),max(abs(check$value-check$prior))<1e-8)
}
print(filter(scores,outcome=="total_adult",model_score=="increment",group %in% c("gain_both","loss_ac_loss")))
write_precise(effects,response_file("additional","effects.tsv.gz"))
write_precise(scores,response_file("additional","predict.tsv.gz"))
write_precise(conditions,response_file("additional","condition.tsv"))
saveRDS(setNames(lapply(results,"[[","fits"),response_sets),response_file("additional","fits.rds"))
cat("Saved",nrow(effects),"additional effects and",nrow(scores),"prediction summaries in",response_tables,"\n")
