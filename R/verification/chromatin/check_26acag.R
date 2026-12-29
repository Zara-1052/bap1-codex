# verification/chromatin/check_26acag.R
# Require exact location, eligibility, sample and grid keys. Allow
# 1e-11 absolute + 1e-12 relative for ratios and correlations.
# Conditional fits use 1e-9 for base R QR versus NumPy SVD on the
# nonscaled truncated cubic basis. Test level and sign explicitly.
# Working directory: research/R
# Rscript verification/chromatin/check_26acag.R

source("verification/chromatin/compare_tables.R")
out <- "26_igg/tables"
source <- "../reviews/opus_audit/igg_new"
incoming <- function(folder,file) fread(file.path(out,folder,file),na.strings=c("NA",""))
original <- function(file,verifier=FALSE) fread(file.path(source,if(verifier)"verify/results" else "results",file),
                                                   na.strings=c("NA",""))
check <- function(label,x,y,key,fit=FALSE) {
  discrete <- c("n","n_mb","n_windows","eligible","decision")
  fields <- setdiff(names(x)[vapply(x,is.numeric,TRUE)],c(key,discrete))
  signed <- grep("pearson|spearman|^r_|^rho_|^R2|r_residuals|ub_map|log2_",fields,value=TRUE)
  compare_tables(label,x,y,key,fields,if(fit)1e-9 else 1e-11,1e-12,
                 thresholds=setNames(rep(list(0),length(signed)),signed))
}
keys <- list(mb_shapes=c("chrom","mb"),mb_correlations=c("a","b"),mb_bchange_models=c("map_dates","predictor"),
             mb_bchange_fit=c("subset","background"))
for (name in names(keys)) {
  file <- paste0(name,if (name=="mb_shapes") ".tsv.gz" else ".tsv")
  check(paste0("26ac_",name),incoming("spatial",file),original(file),keys[[name]],grepl("bchange",name))
}
selected <- incoming("spatial","background_search.tsv.gz")
minimum <- selected[,.(n=.N,chosen=sum(selected),ok=sum(admissible),
                        best=which.min(sse),ix=which(selected)),by=.(subset,background)]
print(minimum)
stopifnot(all(minimum$n==24000),all(minimum$chosen==1L),all(minimum$best==minimum$ix))
fitted <- readRDS(file.path(out,"spatial/quiet_models.rds"))
stopifnot(length(fitted)==18L)
for (model in fitted) for (side in c("A","B")) {
  ols <- model[[side]]
  stopifnot(max(abs(drop(ols$design%*%ols$coefficients)-ols$predicted))<1e-8,
            max(abs(ols$y-ols$predicted-ols$residuals))<1e-10)
}
keys <- list(mb_b_bound=c("shape","source"),mb_bound_frag=c("shape","library"),
     mb_bound_frag_windows=c("chrom","mb"),mb_bound_robust=c("variant","shape","library"),
     mb_lowmap_check="n_windows")
for (name in names(keys)) {
  filename <- paste0(name,if(name=="mb_bound_frag_windows") ".tsv.gz" else ".tsv")
  x <- incoming("bounds",filename)
  y <- original(filename)
  fields <- names(y)
  if(name=="mb_b_bound") x <- x[denominator=="eligible"] else x <- x[rule=="cre"]
  check(paste0("26ae_",name),x[,..fields],y,keys[[name]])
}
verified <- incoming("matched","mb_bound_verify.tsv")
check("26af_comparison",verified[rule=="cre",!"rule"],original("mb_bound_verify.tsv",TRUE),"lib")
masks <- incoming("matched","mb_shape_masked.tsv")
check("26ag_masked",masks,original("mb_shape_masked.tsv",TRUE),"variant")
x <- incoming("matched","mb_map_corr_verify.tsv")
y <- fread(file.path(source,"verify/results/mb_map_corr_verify.tsv"),header=TRUE)
setnames(y,c("term","value"))
z <- data.table(term=names(x),value=as.numeric(x[1L]))
check("26ag_geometric",z,y,"term")
cat("All quiet maps, grid estimates and independent regional bounds tested.\n")
