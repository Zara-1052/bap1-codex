# 29_k36/section_29k07_gene_classification.R
# Which genes supported the older six-mark association and pathway labels?
# Unit    a complete six-mark gene for regression, or a 5mCG-gain gene for descriptive labels
# Inputs  29k06 regenerated gene and assay table
# Outputs 29_k36/tables/legacy/ complete-case flags, null and logistic fits, two priority orders and overlap counts
# From research/R in mariner_env run
# Rscript 29_k36/section_29k07_gene_classification.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_k36/tables/legacy"
d <- readRDS(file.path(out,"assigned_markers.rds"))
folds <- c("atac_fold","k27ac_fold","k27me3_fold","k119ub_fold","me2_fold","me3_fold")

# 29k07.1  Construct the actual binary outcome and audit missingness ----
# A regression gene must have six fold changes. Every retained gene
# consequently has at least one significant H3K36me2 peak. The
# classification below uses a much broader 5mCG-positive population.
d[,hyper:=mc_sig & mc_diff>0]
d[,observed:=complete.cases(d[,c(folds,"mc_diff","mc_sig"),with=FALSE])]
print(d[,.N,by=.(observed,hyper)])
model_data <- d[observed==TRUE]
stopifnot(all(model_data$me2_fdr<.05))
print(head(d[observed==FALSE,.(gene,mc_sig,me2_fold,me3_fold,k119ub_fold)]))
fwrite(d[,.(gene,hyper,observed)],file.path(out,"classification_population.tsv.gz"),sep="\t")

# 29k07.2  Compare six versus four predictors on the same 483 genes ----
# The historical R fit used default convergence. The later audit used
# a tighter likelihood tolerance. Both include an intercept, and each
# odds ratio refers to one unit in the corresponding log2 fold change.
form <- reformulate(folds,response="hyper")
null <- glm(hyper~1,data=model_data,family=binomial())
four <- glm(reformulate(folds[1:4],response="hyper"),data=model_data,family=binomial())
original <- glm(form,data=model_data,family=binomial())
repeated <- glm(form,data=model_data,family=binomial(),control=glm.control(epsilon=1e-14,maxit=100L))
stopifnot(original$converged,repeated$converged)
estimate <- coef(repeated)[folds]
interval <- confint.default(repeated)[folds,]
results <- data.table(term=folds,n=nrow(model_data),hyper=sum(model_data$hyper),estimate=estimate,
    or_recalc=exp(estimate),archived_or=exp(coef(original)[folds]),
    lower=exp(interval[,1]),upper=exp(interval[,2]))
print(results)
write_precise(results,file.path(out,"old_recovered_model.tsv"))
saveRDS(list(unadjusted=null,four=four,six=original,repeated=repeated),file.path(out,"classification_fits.rds"))

# 29k07.3  Preserve measurement absence and assignment precedence ----
# A missing peak fails the positive-call test in this classification.
# The ordering of two simultaneous gains changes the label even though
# it changes neither molecular measurement. No enzyme was assayed here.
z <- d[hyper==TRUE]
for (assay in c("k119ub","me2","me3")) {
  fold <- z[[paste0(assay,"_fold")]]
  fdr <- z[[paste0(assay,"_fdr")]]
  z[,(paste0(assay,"_observed")):=!is.na(fold)]
  z[,(paste0(assay,"_up")):=!is.na(fold) & !is.na(fdr) & fold>0 & fdr<.05]
}
z[,order_me3first:=fcase(k119ub_up & me3_up,"K119ub+me3",k119ub_up & me2_up,"K119ub+me2",
       k119ub_up,"K119ub",me3_up,"me3",me2_up,"me2",default="none")]
z[,order_me2first:=fcase(k119ub_up & me2_up,"K119ub+me2",k119ub_up & me3_up,"K119ub+me3",
       k119ub_up,"K119ub",me2_up,"me2",me3_up,"me3",default="none")]
columns <- c("order_me3first","order_me2first","k119ub_up","me2_up","me3_up",
             "me2_observed","me3_observed","k119ub_observed")
summary <- z[,.(n=.N),by=columns]
print(z[,.N,by=.(order_me3first,order_me2first)])
print(z[,.(genes=.N,me2=sum(me2_observed),me3=sum(me3_observed),changes=sum(order_me3first!=order_me2first))])
write_precise(z[,c("gene",columns),with=FALSE],file.path(out,"classification_labels.tsv.gz"))
fwrite(summary,file.path(out,"old_hyper_overlaps.tsv"),sep="\t")
cat("Saved the association and two classification rules in",out,"\n")
