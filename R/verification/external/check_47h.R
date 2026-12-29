# Rscript verification/external/check_47h.R
# Numerical spline recursion and Cholesky order can differ. Require
# 1e-9 on the predictive scores, 1e-11 on the example basis functions
# and exact sign counts, chromosome membership and held-out batch keys.
source("verification/core/compare.R")
source("shared/formats.R")
source("47_progression/measurements.R")
source("47_progression/holdout.R")
tables <- "47_progression/tables"
ref <- "../investigations/progression/results"
checks <- list()
for (name in c("nonlinear","curve_summary")) {
  file <- paste0(name,".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  key <- intersect(c("panel","metric","model","test_batch","control_split"),names(y))
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  checks[[name]] <- compare_tables(x,y,name,key,setdiff(names(y),c(key,"n","sign_negative")),atol=1e-9)
  checks[[paste0(name,"_signs")]] <- compare_tables(data.frame(x[key],q2=sign(x$q2),rho=sign(x$rho)),
                data.frame(y[key],q2=sign(y$q2),rho=sign(y$rho)),paste0(name,"_signs"),key)
}
Sys.setenv(JOBLIB_MULTIPROCESSING="0")
sk <- reticulate::import("sklearn.preprocessing",convert=FALSE)
basis <- Filter(function(e) is.call(e) && identical(e[[1]],as.name("<-")) &&
  identical(e[[2]],as.name("spline_basis")),as.list(parse("47_progression/section_47h_nonlinear.R")))
eval(basis[[1]])
grid <- readRDS("47_progression/measurements/grid.rds")
x <- get_dna(grid,"grid","total")
d <- prediction_data(x$value,x$companion,prediction_halves(age_halves(),1,0))[,"D"]
train <- x$regions$chrom!="chr9"
B <- spline_basis(d,train)$design
fit <- sk$SplineTransformer(n_knots=7L,degree=3L,knots="quantile",include_bias=FALSE,extrapolation="constant")
f <- fit$fit(matrix(d[train],ncol=1))
Y <- array_from_file(f$transform(matrix(d,ncol=1)))
checks$basis <- compare_tables(as.data.frame(B),as.data.frame(Y),"basis",numeric_fields=paste0("V",1:8),atol=1e-11)
save_comparison(do.call(rbind,checks),"verification/external/47h.tsv")
