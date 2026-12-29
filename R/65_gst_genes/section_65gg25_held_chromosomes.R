# 65_gst_genes/section_65gg25_held_chromosomes.R
# Does measured CAC improve prediction when all windows of a chromosome stay together?
# Unit    One out-of-sample prediction of GST Fold at a February assay window.
# Inputs  65gg23 ordered windows, 66g2 feature tables and 66l6 fitted scores.
# Outputs 65_gst_genes/tables/{held_genome.rds,scores.tsv,held_predictions.tsv.gz}.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_genes/section_65gg25_held_chromosomes.R

suppressPackageStartupMessages(library(data.table))
source("65_gst_genes/gene_inputs.R")
source("66_noncg/feature_tables.R")
x <- query_genes("gst_validation.rds")
previous <- read_gst("GST401_sensitivity.tsv",assay_tables)
histone <- as.vector(rbind(paste0("adult_",pilot_histones,"_log"),
                           paste0("adult_",pilot_histones,"_mid")))
fields <- c("row","GCpct","nref","signal_ok","cg_coverage",histone)
signals <- read_features("GST401",fields)
i <- match(x$row,signals$row)
stopifnot(!anyNA(i),!anyDuplicated(i),!anyDuplicated(signals$row))
data <- cbind(x,signals[i,!"row"])

# 1. Exclude missing chemical measurements if a reference CpG is
# present. Where no CpG exists the CG contribution is zero. The scaled
# density first multiplies a stored single-precision change by ten.
data[is.na(cg_coverage),cg_coverage:=0]
raw <- c("GCpct","nref","cg_coverage","n_CAC")
for (field in c("adult_mCG_diff","adult_hCG_diff")) {
  data[nref==0,(field):=0]
  density <- paste0(field,"_n")
  data[, (density):=float32(10*get(field))*nref/width]
  raw <- c(raw,field,density)
}
non_cg <- c("CA_delta","CAC_delta","CTC_delta","CC_delta")
complete <- c(raw,histone,non_cg,"cg_mc_lfc","cg_hmc_lfc")
eligible <- data$signal_ok & complete.cases(data[,..complete])
data[,fold5:=(as.integer(sub("^chr","",chrom))-1L)%%5L]
data[,eligible:=eligible]
measured <- data[eligible==TRUE]
print(measured[,.N,by=.(fold5,group)])
models <- list(new=c(raw,histone),new_CAC=c(raw,histone,"CAC_delta"),
               new_CH=c(raw,histone,non_cg))

# 2. Fit an intercept and all common columns on four chromosome
# groups. Predict once in the remaining group. No outcomes from an
# omitted chromosome determine the coefficients.
fit_fold <- function(d,predictors,fold) {
  test <- which(d$fold5==fold)
  train <- which(d$fold5!=fold)
  stopifnot(!length(intersect(d$chrom[test],d$chrom[train])))
  design <- cbind(intercept=1,as.matrix(d[,..predictors]))
  fit <- lm.fit(design[train,,drop=FALSE],d$Fold[train])
  if (fit$rank<ncol(design)) {print(coef(fit));stop("Rank deficient predictor set")}
  predicted <- as.numeric(design[test,,drop=FALSE] %*% coef(fit))
  list(test=test,prediction=predicted,coefficients=coef(fit))
}
example <- fit_fold(measured,models$new_CAC,0L)
print(head(data.frame(measured[example$test,.(chrom,start,end,Fold)],predicted=example$prediction)))

# 3. Refit without above-threshold GST tests for a second analysis.
# Compute R² once across all held-out predictions per population. The
# previous implementation used the stored single-precision response.
populations <- list(clean=measured,below_threshold=measured[group=="invariant"])
scores <- predictions <- coefficients <- list()
for (subset in names(populations)) for (name in names(models)) {
  d <- populations[[subset]]
  id <- paste(subset,name)
  folds <- lapply(0:4,function(fold) fit_fold(d,models[[name]],fold))
  estimates <- rep(NA_real_,nrow(d))
  for (fit in folds) estimates[fit$test] <- fit$prediction
  stopifnot(all(is.finite(estimates)))
  r2 <- 1-sum((d$Fold-estimates)^2)/sum((d$Fold-mean(d$Fold))^2)
  earlier <- previous$R2[previous$outcome=="Fold" & previous$subgroup==subset & previous$model==name]
  stopifnot(length(earlier)==1L)
  scores[[id]] <- data.frame(subset,model=name,n=nrow(d),R2=r2,previous=earlier,error=r2-earlier)
  predictions[[id]] <- data.frame(subset,model=name,row=d$row,fold=d$fold5,
                          verification_row=d$verification_row,observed=d$Fold,prediction=estimates)
  coefficients[[id]] <- do.call(rbind,lapply(folds,"[[","coefficients"))
}
summary <- rbindlist(scores)
print(summary)
write_precise(summary,file.path(gene_out,"scores.tsv"))
write_precise(rbindlist(predictions),file.path(gene_out,"held_predictions.tsv.gz"))
saveRDS(list(measured=measured,excluded=data[eligible==FALSE],models=models,coefficients=coefficients),
         file.path(gene_out,"held_genome.rds"))
cat("Saved all 30 chromosome folds and six pooled scores in",gene_out,"\n")
