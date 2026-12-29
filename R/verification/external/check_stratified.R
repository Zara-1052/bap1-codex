# Rscript verification/external/check_stratified.R
# Recreate the complete original solver control, including its PCG64
# draws, then fit both a weighted R GLM and the historical statsmodels
# GLM with explicit intercept columns. Weight bound 1e-8, moment 1e-7.
source("shared/formats.R")
source("shared/precision.R")
source("shared/stratified_overlap.R")
Sys.setenv(JOBLIB_MULTIPROCESSING="0")
np <- reticulate::import("numpy",convert=FALSE)
sm <- reticulate::import("statsmodels.api",convert=FALSE)
special <- reticulate::import("scipy.special",convert=FALSE)
rng <- np$random$default_rng(5437871L)
draws <- list()
n <- c(301L,500L,1091L,212L)
groups <- c(9L,40L,12L,2L)
columns <- c(5L,3L,7L,0L)
summary <- list()
for (j in 1:4) {
  x <- rng$normal(size=reticulate::tuple(n[j],columns[j]))
  group <- rng$integers(groups[j],size=n[j])
  intercept <- np$take(rng$normal(size=groups[j]),group)
  linear <- np$add(intercept,np$multiply(np$matmul(x,rng$normal(size=columns[j])),.4))
  y <- array_from_file(np$less(rng$uniform(size=n[j]),special$expit(linear)))
  raw <- array_from_file(x)
  ids <- array_from_file(group)
  draws[[j]] <- list(x=raw,case=y,stratum=ids)
  fit <- stratified_overlap(raw,y,ids,ridge=0)
  # Derive valid groups and their initial weights independently.
  tab <- table(ids,factor(y,levels=c(FALSE,TRUE)))
  w0 <- apply(tab,1,min)[as.character(ids)]/tab[cbind(match(ids,rownames(tab)),as.integer(y)+1L)]
  i <- w0>0
  design <- cbind(model.matrix(~0+factor(ids[i])),raw[i,,drop=FALSE])
  reference <- sm$GLM(np$array(as.numeric(y[i])),np$array(design),family=sm$families$Binomial(),
                       freq_weights=np$array(as.numeric(w0[i])))$fit(maxiter=150L,tol=1e-11)
  estimate <- glm.fit(design,as.numeric(y[i]),weights=w0[i],family=quasibinomial(),
                      control=glm.control(epsilon=1e-11,maxit=150L))
  stopifnot(reticulate::py_to_r(reference$converged),estimate$converged,all(fit$included==i))
  for (method in c("R","statsmodels")) {
    p <- if (method=="R") estimate$fitted.values else array_from_file(reference$predict())
    z <- rbind(w0[i]*p*!y[i],w0[i]*(1-p)*y[i])
    z <- z/rowSums(z)
    difference <- fit$weights[,i]-z
    summary[[length(summary)+1L]] <- data.frame(method,n=n[j],groups=groups[j],k=columns[j],
       updates=fit$diagnostics$updates,max_difference=max(abs(difference)),moment=max(abs(difference%*%design)))
  }
}
saveRDS(draws,"verification/external/stratified_draws.rds")
checks <- do.call(rbind,summary)
print(checks)
write_precise(checks,"verification/external/stratified.tsv")
stopifnot(all(checks$updates==rep(c(5,5,4,0),each=2)),max(checks$max_difference)<1e-8,max(checks$moment)<1e-7)
