# 65_gst_genes/section_65gg18_predictor_models.R
# How well do baseline 5hmCG and H2AK119ub predict a reported DNA change?
# Unit    A gene with every predictor observed in its comparison.
# Inputs  65gg17 reconstructed laboratory datasets, prior to and after TSV export.
# Outputs 65_gst_genes/tables/native_section{23,24}_model_reproduction.tsv,
#         predictor_fits.rds, predictor_coefficients.tsv and predictor_ties.tsv.
# From research/R in cleave run
# Rscript 65_gst_genes/section_65gg18_predictor_models.R

suppressPackageStartupMessages(library(pROC))
source("65_gst_genes/gene_inputs.R")
source("65_gst_genes/prediction_models.R")
data <- query_genes("predictor_populations.rds")

# 1. Fit one 5hmCG model from the original pre-export data. Compare
# with an audit using only the 15 significant digits written to the
# historical files. Values tied in the file can be distinct in memory.
as_stored <- function(x) {
  for (field in names(x)[vapply(x,is.double,TRUE)])
     x[[field]] <- as.numeric(sprintf("%.15g",x[[field]]))
  x
}
first <- data$model23
lab <- glm(significant~wt_hmc,data=first,family=binomial())
response <- predict(lab,type="response")
auc <- pROC::auc(pROC::roc(first$significant,response,quiet=TRUE))
print(auc)
old23 <- data$export23[is.finite(data$export23$gb_ctrl_signal),]
audit23 <- as_stored(old23)
model <- standard_logit(audit23,"significant","wt_hmc")
print(model$coefficients)
cat("Before TSV export,",length(unique(first$wt_hmc)),"distinct predictors. After,",
    length(unique(audit23$wt_hmc)),"with audit AUC",model$area,"\n")

# 2. The 5mCG model requires an assigned ATAC peak and measured RNA.
# The outcome is a significant gain, unlike either direction in 5hmCG.
# The reported comparison used a logit GLM on unscaled predictors.
# The audit fitted standardized predictors and ranked linear scores.
# Use R's GLM fit here. 65gg18b separates a last-row numerical tie
# in the historical BLAS calculation from the estimates themselves.
sets <- list("23"=list(source=data$model23,printed=audit23,target="significant",terms=change_h),
             "24"=list(source=data$model24,printed=as_stored(data$export24),
                       target="hyper_dmr",terms=increase_m))
fits <- coefficients <- summaries <- ties <- list()
for (number in names(sets)) {
  spec <- sets[[number]]
  initial <- spec$source
  printed <- spec$printed
  target <- spec$target
  null <- glm(reformulate("1",target),data=initial,family=binomial())
  rows <- list()
  for (name in names(spec$terms)) {
    inputs <- spec$terms[[name]]
    audit <- standard_logit(printed,target,inputs)
    betas <- audit$coefficients[-1]
    coefficients[[name]] <- data.frame(section=number,model=name,term=inputs,
        mean=audit$mean,sd=audit$sd,coefficient=betas)
    rows[[name]] <- data.frame(model=name,n=nrow(printed),n_positive=sum(printed[[target]]),
          AUC=audit$area,standardized_coefficients=paste(sprintf("%s=%.6g",inputs,betas),collapse=","))
    original <- glm(reformulate(inputs,target),data=initial,family=binomial())
    fitted <- predict(original,type="response")
    roc <- pROC::roc(initial[[target]],fitted,direction="<",quiet=TRUE)
    ci <- as.numeric(pROC::ci.auc(roc))
    original_auc <- as.numeric(pROC::auc(roc))
    stopifnot(abs(original_auc-auc_ranks(fitted,initial[[target]]))<1e-12)
    raw_audit <- standard_logit(initial,target,inputs)
    # Distinct 5hmCG values combined with identical other predictors
    # can collapse to one predictor combination on decimal export.
    ties[[name]] <- data.frame(section=number,model=name,n=nrow(initial),
       raw_combinations=sum(!duplicated(initial[inputs])),
       printed_combinations=sum(!duplicated(printed[inputs])),
       raw_scores=length(unique(fitted)),printed_scores=length(unique(audit$linear)),
       aic=AIC(original),auc=original_auc,auc_ci_lower=ci[1],auc_ci_upper=ci[3],
       mcfadden_r2=as.numeric(1-logLik(original)/logLik(null)),raw_logit_auc=raw_audit$area,
       audit_auc=audit$area,auc_change=audit$area-original_auc)
    fits[[name]] <- list(audit=audit,raw_audit=raw_audit,
          original=list(gene=initial$gene,measurements=initial[inputs],target=initial[[target]],
                        coefficients=coef(original),probability=fitted))
  }
  summaries[[number]] <- do.call(rbind,rows)
  write_precise(summaries[[number]],file.path(gene_out,paste0("native_section",number,"_model_reproduction.tsv")))
}
print(summaries)
result <- do.call(rbind,ties)
print(result)
write_precise(do.call(rbind,coefficients),file.path(gene_out,"predictor_coefficients.tsv"))
write_precise(result,file.path(gene_out,"predictor_ties.tsv"))
saveRDS(fits,file.path(gene_out,"predictor_fits.rds"))
cat("Saved all seven input designs, scores and tie diagnostics in",gene_out,"\n")
