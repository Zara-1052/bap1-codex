# 65_methylation_context/context_models.R
# Each context, chromosome set, assay and estimator has a separate
# multiple-testing family. Retain p=1 for excluded constant profiles.
source("65_methylation_context/context_inputs.R")
source("08_pool_models/paired_models.R")
interactions <- c("GxS","GxB","BxS","GxBxS")

# Moderate contrasts on angular or percentage scales. The count audit
# excludes constant responses and any row with negligible residual SD.
# The extract review checks total variance instead. Keep that choice
# distinct from the superseded all-row fit used only for diagnosis.
moderate_context <- function(y,design,sites,screen="residual") {
  stopifnot(ncol(y)==nrow(design),qr(design)$rank==ncol(design),all(is.finite(y)),all(sites>0))
  eligible <- switch(screen,
    residual=rowSums(abs(y-rowMeans(y)))>1e-12,
    variance=apply(y,1L,var)>1e-12,
    all=rep(TRUE,nrow(y)))
  fit <- limma::lmFit(y[eligible,,drop=FALSE],design)
  if (screen=="residual") {
    keep <- is.finite(fit$sigma) & fit$sigma>1e-10
    if (!all(keep)) {
      eligible[which(eligible)[!keep]] <- FALSE
      fit <- limma::lmFit(y[eligible,,drop=FALSE],design)
    }
  }
  fit <- limma::eBayes(fit,trend=log10(sites[eligible]),robust=TRUE)
  list(rows=which(eligible),design=design,fit=fit,n=nrow(y))
}
moderated_term <- function(model,term) {
  fit <- model$fit
  i <- model$rows
  result <- data.frame(beta=rep(NA_real_,model$n),s2post=NA_real_,df=NA_real_,p=1)
  result$beta[i] <- fit$coefficients[,term]
  result$s2post[i] <- fit$s2.post
  result$df[i] <- fit$df.total
  result$p[i] <- fit$p.value[,term]
  result$q <- p.adjust(result$p,"BH")
  result
}

# One pair of count columns per physical pool. Conditioning on each
# pool's nuisance intercept removes the overall library size effect.
# The success intercept is also needed in addition to sex, batch and G.
paired_context <- function(success,depth,design) {
  failure <- depth-success
  keep <- rowSums(success)>0 & rowSums(failure)>0
  y <- matrix(0,sum(keep),2L*ncol(success))
  y[,c(TRUE,FALSE)] <- success[keep,]
  y[,c(FALSE,TRUE)] <- failure[keep,]
  paired <- edgeR::modelMatrixMeth(design)
  stopifnot(min(y)>=0,qr(paired)$rank==ncol(paired),
            all(paired[c(TRUE,FALSE),ncol(paired)]==design[,"gt"]),
            all(paired[c(FALSE,TRUE),ncol(paired)]==0))
  fit <- edgeR::glmQLFit(y,design=paired,lib.size=rep(1e6,16),robust=TRUE,legacy=FALSE)
  test <- edgeR::glmQLFTest(fit,coef=ncol(paired))
  result <- data.frame(beta=rep(NA_real_,nrow(success)),s2post=NA_real_,df=NA_real_,p=1)
  result$beta[keep] <- test$table$logFC
  result$p[keep] <- test$table$PValue
  result$q <- p.adjust(result$p,"BH")
  diagnostics <- list(design=paired,rows=which(keep),count_digest=digest::digest(y,algo="sha256"),
    offset=unique(c(fit$offset)),dispersion=fit$dispersion,df=fit$df.total,prior=fit$df.prior)
  list(tests=result,diagnostics=diagnostics)
}

# Compare the sex contrast with one interaction using the same fit,
# residual degrees of freedom, and BH family size. Each coefficient
# is tested separately. The four controls reuse all eight measurements.
sex_design <- function(orthogonal,other) {
  cbind(1,G=orthogonal[,"G"],B=orthogonal[,"B"],S=orthogonal[,"S"],X=orthogonal[,other])
}
sex_check <- function(y,sites,orthogonal,other,screen="residual") {
  design <- sex_design(orthogonal,other)
  model <- moderate_context(y,design,sites,screen)
  sex <- moderated_term(model,"S")
  interaction <- moderated_term(model,"X")
  report <- data.frame(tested=c("S",other),n=nrow(y),
       calls=c(sum(sex$q<.05),sum(interaction$q<.05)),
       p_lt_001=c(sum(sex$p<.001),sum(interaction$p<.001)))
  list(design=design,rows=model$rows,sex=sex,interaction=interaction,report=report)
}
