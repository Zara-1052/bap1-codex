# 29_contacts/nearby_models.R
# Five windows × seven possible partner signals. Contact information
# is evaluated only after adding the symmetric linear neighborhood.
source("29_polycomb/regularized_fit.R")
source("29_contacts/neighbor_precision.R")
source("shared/precision.R")
bands <- c("2_4","5_10","11_20","21_40","41_80")
required_lags <- paste0("N",bands)
short_adjustment <- c("ub_d","ac_d","ub_c","ac_c","lnref","gc",required_lags,paste0("heterogeneity",bands))
base_context <- c("Fold","Conc_ctrl","lnwidth","ub_c","ub_d","ac_c","ac_d","gc","lnref","lntss",
                  "e_me3_c","atac_c","pc_c")
full_adjustment <- unique(c(short_adjustment,base_context,"atac_d","pc_d","e_me3_d","e_ub_d",
                     "e_ac_d","k36me2_d","ring_d","z_c","rna_cov_change","f_ac_d","f_ub_d"))
adjustments <- list(short=short_adjustment,full=full_adjustment)
partner_signals <- function(fold) c(change=paste0("A",fold,"_diff"),prior="P_wt",
                                      baseline=paste0("A",fold,"_wt"),early_delta="P_diff",K36="Kdiff")
neighbor_models <- function(adjustment,signal) {
  symmetric <- paste("linear",signal,bands,sep="_")
  expanded <- c(adjustment,symmetric)
  list(local=adjustment,linear=expanded,
       observed=c(expanded,paste("observed",signal,bands,sep="_")),
       displace=c(expanded,paste("displace",signal,bands,sep="_")),
       remote=c(expanded,paste("remote",signal,bands,sep="_")))
}
# Standardize each predictor only among the other chromosomes. The
# intercept is not penalized. Retain a row for every held-out location.
predict_chromosomes <- function(d,predictors,target) {
  x <- as.matrix(d[,..predictors])
  y <- matrix(d[[target]],ncol=1L)
  stopifnot(all(is.finite(x)),all(is.finite(y)))
  prediction <- numeric(nrow(d))
  for (chr in unique(d$chrom)) {
    held <- d$chrom==chr
    prediction[held] <- ridge_forecast(x[!held,,drop=FALSE],y[!held,,drop=FALSE],x[held,,drop=FALSE])
  }
  prediction
}
# Denominators are centered on the common evaluation population mean.
# The original response and SST were float32. Predictions and prediction
# errors were doubles. Keep a separate double SST to assess precision.
prediction_score <- function(y,prediction,chrom) {
  center <- float32(sum_single(y)/length(y))
  sst <- float32(float32(y-center)^2)
  squared_error <- (y-prediction)^2
  q2 <- 1-sum(squared_error)/sum_single(sst)
  q2_double <- 1-sum(squared_error)/sum((y-mean(y))^2)
  rho <- cor(y,prediction,method="spearman")
  cells <- data.table(chrom,sst,squared_error)
  by_chr <- cells[,.(n=.N,sst=sum_single(sst),sse=sum(squared_error)),by=chrom][order(chrom)]
  list(overall=data.table(n=length(y),q2=q2,rho=rho,q2_double=q2_double),chrom=by_chr)
}
