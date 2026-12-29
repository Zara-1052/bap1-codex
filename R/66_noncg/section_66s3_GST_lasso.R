# 66_noncg/section_66s3_GST_lasso.R
# Which predictors survive the laboratory's ten-fold LASSO?
# Unit  an eligible GST interval assigned to one random test fold
# Inputs  66s1 predictor lists and 66s2 reproduced numeric model inputs
# Outputs  66_noncg/tables/legacy62/{lasso_features,lasso_path,lasso_cv}.tsv,
#          lasso_assignments.tsv.gz and lasso_lambdas.tsv
# Working directory  research/R. Rscript 66_noncg/section_66s3_GST_lasso.R
# Use the installed R_env with glmnet and one BLAS thread.

suppressPackageStartupMessages({ library(data.table); library(glmnet) })
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy62"
data <- readRDS(file.path(out,"model_inputs.rds"))
predictors <- readRDS(file.path(out,"peaks.rds"))$models
seed <- 42L
cat("glmnet",as.character(packageVersion("glmnet")),"\n")

# 66s3.1  The original split reassigns peaks, not entire chromosomes
# Reset the same seed before each fit and keep the fold IDs. Neighboring
# intervals in training and test sets limit comparison to 66q7.
lasso <- function(d, model) {
    fields <- model$full
    x <- as.matrix(d[, ..fields])
    y <- d[[model$response]]
    stopifnot(all(is.finite(y)),all(is.finite(x)))
    set.seed(seed)
    cv <- cv.glmnet(x,y,alpha = 1,nfolds = 10L,keep = TRUE)
    set.seed(seed)
    expected <- sample(rep(seq_len(10L),length.out = nrow(d)))
    stopifnot(identical(cv$foldid,expected))
    # One standard error favors a sparser solution over the minimum
    # prediction-error penalty. Save the two coefficient vectors separately.
    beta <- function(s) as.numeric(coef(cv,s = s)[-1L,1])
    selected <- data.table(predictor = fields,beta_1se = beta("lambda.1se"), beta_min = beta("lambda.min"))
    print(selected)
    fit <- glmnet(x,y,alpha = 1)
    stopifnot(identical(fit$lambda,cv$lambda))
    path <- as.matrix(coef(fit))[-1L, ,drop = FALSE]
    list(selected = selected,
         path = data.table(predictor = rep(fields,ncol(path)),
                log_lambda = rep(log(fit$lambda),each = length(fields)),coefficient = as.vector(path)),
         scores = data.table(lambda = cv$lambda,mean_mse = cv$cvm,se = cv$cvsd,nonzero = cv$nzero),
         limits = data.table(lambda_min = cv$lambda.min,lambda_1se = cv$lambda.1se),
         folds = data.table(d[,.(Chr,Start,End)],fold = cv$foldid))
}
binding <- lasso(data[binding_valid == TRUE], predictors$binding)
change <- lasso(data[change_valid == TRUE], predictors$change)

# 66s3.2  The earlier table uses only control column names. Keep the
# change-column name too so a coefficient cannot be mistaken for a level.
fields <- data.table(predictor = binding$selected$predictor,
         differential_predictor = change$selected$predictor,
         binding_coef_1se = binding$selected$beta_1se,
         binding_coef_min = binding$selected$beta_min,
         diff_coef_1se = change$selected$beta_1se,
         diff_coef_min = change$selected$beta_min)
stopifnot(identical(sub("_ctrl_log$","",fields$predictor),sub("_log2fc$","",fields$differential_predictor)))
write_precise(fields,file.path(out,"lasso_features.tsv"))
together <- function(key) rbindlist(list(binding = binding[[key]],change = change[[key]]),idcol = "kind")
write_precise(together("path"),file.path(out,"lasso_path.tsv"))
write_precise(together("scores"),file.path(out,"lasso_cv.tsv"))
write_precise(together("limits"),file.path(out,"lasso_lambdas.tsv"))
write_precise(together("folds"),file.path(out,"lasso_assignments.tsv.gz"))
cat("Saved both ten-fold model comparisons in",out,"\n")
