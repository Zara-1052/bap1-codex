# Rscript verification/external/check_84f.R
# Require the full input exactly. Cholesky and matrix reductions can
# differ, so allow 1e-11 absolute per weight, well below the original
# gradient criterion of 1e-7. Also verify the stationarity equations
# directly using measured feature means and fitted probabilities.
source("84_spatial_recount/neutral_design.R")
source("84_spatial_recount/newton_balance.R")
source("verification/core/compare.R")
proof <- "verification/external/iterations/84"
x <- readRDS(file.path(audit_tables,"design_first.rds"))
y <- read_parquet(file.path(proof,"scale/first_design.parquet"))
# The archive DataFrame kept two Booleans through .loc, then
# to_numpy(float) converted them to 0 and 1 for the fit.
stopifnot(is.logical(y$prom),is.logical(y$island))
y$prom <- as.numeric(y$prom)
y$island <- as.numeric(y$island)
tests <- list()
tests$inputs <- compare_tables(x[names(y)],y,"ordered features")
w <- read_tsv(file.path(audit_tables,"weights_first.tsv"))
old <- read_parquet(file.path(proof,"fits/current/weights.parquet"))
tests$first <- compare_tables(w,old[old$fit==0,names(w)],"Newton fit",NULL,"w",1e-11)
raw <- as.matrix(x[setdiff(names(x),c("group","row"))])
arms <- c("neither","U","A","both")
fit <- newton_balance(raw,w$group,arms)
stopifnot(all(fit$w==w$w),max(abs(colSums(fit$coefficient)))<1e-12)
X <- sweep(sweep(raw,2,colMeans(raw)),2,ifelse(fit$spread<1e-7,1,fit$spread),"/")
H <- helmert_rows(4L)
mu <- t(vapply(seq_along(arms),function(j) {
  i <- which(w$group==arms[j])
  odds <- log(w$w[i])-drop(X[i, ]%*%fit$coefficient[j, ])
  stopifnot(diff(range(odds))<1e-11)
  colSums(X[i, ]*w$w[i])
},numeric(ncol(X))))
error <- max(abs(H%*%(mu+.003*fit$coefficient)))
cat("Stationarity error",error,"\n")
stopifnot(error<1e-7)
save_comparison(do.call(rbind,tests),"verification/external/84f.tsv")
