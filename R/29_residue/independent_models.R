# 29_residue/independent_models.R
# This second parameterization uses individual library scores
# to estimate each arm separately and checks the contrasts.
source("29_residue/gene_arms.R")
direct_fit <- function(meta,values,rna=FALSE) {
  d <- data.frame(mut=as.integer(meta$condition=="mut"),y=as.vector(values))
  if (rna) {
    d$batch <- interaction(meta$age_days,meta$sex,meta$birth_date,meta$collection_date,drop=TRUE)
  } else {
    if (uniqueN(meta$collection)>1L) d$batch <- factor(meta$collection)
    if (uniqueN(meta$sex)>1L) d$sex <- factor(meta$sex)
  }
  fit <- lm(y~.,d)
  ci <- confint(fit,"mut")
  data.table(estimate=unname(coef(fit)["mut"]),low=ci[1L],high=ci[2L],
    variance=vcov(fit)["mut","mut"],df=as.numeric(df.residual(fit)))
}
age_increment <- function(early,adult) {
  theta <- adult$estimate-early$estimate
  variance <- early$variance+adult$variance
  df <- variance^2/(early$variance^2/early$df+adult$variance^2/adult$df)
  half <- qt(.975,df)*sqrt(variance)
  data.table(estimate=theta,low=theta-half,high=theta+half,variance,df)
}
# These quantities are rederived from counts to avoid validating
# an RPKM value merely by reading the same rounded number twice.
marker_logs <- function(mark,genes) {
  root <- if (mark=="ub") file.path(study_tables,"extension") else study_tables
  meta <- fread(file.path(root,paste0("coding_",mark,"_libraries.tsv")))
  counts <- fread(file.path(root,paste0("gene_fragment_",mark,"_counts.tsv.gz")))
  measurements <- list()
  for (location in c("local","interior","tss")) {
    z <- counts[area==location & mode=="map30"][match(genes$ensembl,ensembl)]
    stopifnot(identical(z$ensembl,genes$ensembl))
    m <- as.matrix(z[,meta$key,with=FALSE])
    measurements[[location]] <- log2(.025+m*1e9/outer(z$bp,meta$map30))
  }
  measurements$local_minus_tss <- measurements$local-measurements$tss
  measurements$local_minus_interior <- measurements$local-measurements$interior
  list(meta=meta,signal=measurements)
}
recheck_row <- function(label,assay,location,contrast,kind,fit,reported=NULL) {
  delta <- NA_real_
  if (!is.null(reported)) {
    stopifnot(nrow(reported)==1L)
    fields <- c("estimate","low","high")
    delta <- max(abs(as.numeric(fit[,..fields])-as.numeric(reported[,..fields])))
    if (delta>1e-7 || !is.finite(delta)) {
      print(label)
      stop("Independent fit differs in ",assay," ",location," ",contrast," ",kind)
    }
  }
  cbind(label,assay=assay,location=location,contrast=contrast,kind=kind,
        fit[,.(estimate,low,high,df)],maximum_error=delta)
}
# Initial unnormalized weights in the verification are
# complements of the fitted probability for the opposite arm.
gene_propensity <- function(d,chosen) {
  features <- c(basic_gene,history_marks)
  standardized <- as.data.frame(scale(as.matrix(d[,..features])))
  model <- glm(chosen~.,data=standardized,family=binomial(),
               control=glm.control(epsilon=1e-11,maxit=120))
  stopifnot(model$converged)
  ifelse(chosen,1-fitted(model),fitted(model))
}
