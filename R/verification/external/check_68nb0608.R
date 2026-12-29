# Rscript verification/external/check_68nb0608.R
# Predictions and added-term estimates are compared at the same
# tolerance as the signed regressions. Individual prediction checks
# used full precision. QR residual checks must be below 1e-8 here
# and in the archive. All identifiers and denominators remain exact.
source("verification/external/nano_compare.R")
source("68_response/held_out_predictions.R")
metrics <- c(interval_fields,"split_min","split_max")
base <- c("group","model","outcome")
checks <- list(
 compare_nano(response_tables,"phenotype_predict.tsv.gz",c(base,"model_score","version","sample"),metrics,2e-8,5.1e-10),
 compare_nano(response_tables,"additional_predict.tsv.gz",c(base,"model_score"),metrics,2e-8,5.1e-10),
 compare_nano(response_tables,"additional_effects.tsv.gz",c(base,"variable"),metrics,2e-8,5.1e-10),
 compare_nano(response_tables,"additional_condition.tsv",c("group","model"),"max_condition",1e-9,1e-9),
 compare_nano(response_tables,"validate_prediction.tsv",c("group","split"),c(prediction_fields,"max_coefficient_error"),1e-8))
direct <- read_response("validate_prediction.tsv")
raw <- read_tsv(file.path(nano_reference,"validate_prediction.tsv"))
stopifnot(max(direct$max_coefficient_error,raw$max_coefficient_error)<1e-8)
# The direct test and independent blocked calculation also agree on
# each of the eight individual prediction scores, before averaging.
error <- readRDS(file.path(response_tables,"prediction_errors.rds"))
for (i in seq_len(nrow(direct))) {
   panel <- paste("primary",direct$group[i],"quality","mean",sep=":")
   row <- error[[panel]][[as.character(direct$split[i])]]
   stopifnot(!is.null(row))
   pred <- row$values[1,paste("total_adult",prediction_fields,sep=":")]
   stopifnot(max(abs(pred-unlist(direct[i,prediction_fields])))<1e-8)
}
save_comparison(dplyr::bind_rows(checks),"verification/external/68nb0608.tsv")
