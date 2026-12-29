# Rscript verification/external/check_47g.R
# Cross-products and LAPACK solve on unscaled percentages and their
# squares. Bound differences in the coefficients by 1e-7 plus one
# displayed step. Require tighter absolute agreement (1e-8) on scores
# and 1e-9 on chromosome contributions, plus one displayed step. Region
# predictions used seven digits. Keep model decisions and counts exact.
source("verification/core/compare.R")
tables <- "47_progression/tables"
ref <- "../investigations/progression/results"
types <- c("accuracy","coefficients","controls","increments")
checks <- list()
decisions <- list()
for (tag in c("test_long","test_genes","test_grid","test_ub","test_ring","holdout")) for (type in types) {
  name <- paste(tag,type,sep="_")
  file <- paste0(name,if (tag=="holdout") ".tsv" else ".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  key <- intersect(c("panel","metric","test_batch","early_split","model","feature","old","new"),names(y))
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  exact <- c(key,"n","positive")
  tolerance <- switch(type,coefficients=1e-7,increments=1e-9,1e-8)
  checks[[name]] <- compare_tables(x,y,name,key,setdiff(names(y),exact),atol=tolerance,rtol=1e-8)
  fields <- intersect(c("q2","control_q2","center_q2","gain",paste0("numerator_",1:19)),names(y))
  if (length(fields)) {
    signed <- function(z) data.frame(z[key],lapply(z[fields],sign))
    decisions[[name]] <- compare_tables(signed(x),signed(y),paste0(name,"_signs"),key)
  }
}
for (panel in c("long","genes","grid")) for (metric in c("share","total","hmc")) {
  name <- paste(panel,metric,"holdout",sep="_")
  file <- paste0(name,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  checks[[name]] <- compare_tables(x,y,name,numeric_fields=setdiff(names(y),c("id","chrom",
      "B1_observed","B2_observed")),atol=1e-9,rtol=1e-6)
  decisions[[name]] <- compare_tables(sign_table <- as.data.frame(sign(as.matrix(x[-(1:2)]))),
                                     as.data.frame(sign(as.matrix(y[-(1:2)]))),paste0(name,"_signs"))
}
save_comparison(do.call(rbind,c(checks,decisions)),"verification/external/47g.tsv")
