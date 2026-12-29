# Rscript verification/external/check_53_decomposition.R
# Recreate the separate 24-window fixture from decompose_report.py.
# Direct fits have one intercept per positive-weight window and a
# different weight vector for each component.
source("53_sequence/composition_fits.R")
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(26414L)
n <- array_from_file(rng$integers(2L,12L,24L))
window <- rep(seq_along(n),n)
x <- array_from_file(rng$normal(size=reticulate::tuple(length(window),p)))
colnames(x) <- chemical_features
v <- array_from_file(rng$uniform(10,90,size=reticulate::tuple(length(window),4L)))
v[window==2, ] <- 0
v[window==3,c(1,3)] <- 0
design <- composition_design(x,window)
moments <- colSums(composition_moments(v,design))
stopifnot(moments[3]==2,moments[4]==1)
rows <- list()
for (model in models_composition) {
  fit <- composition_fit(moments,model)
  variables <- model_terms[[model]]
  d <- cbind(x[,variables],model.matrix(~0+factor(window)))
  y <- w <- matrix(0,nrow(v),12L)
  for (j in seq_along(n)) {
    i <- which(window==j)
    measure <- v[i, ]
    a <- colMeans(measure)
    t <- (a[1]+a[3])/2
    base <- (measure[,1]+measure[,3])/2
    h <- (measure[,2]+measure[,4])/2
    amount <- if (t>0) base*(a[2]+a[4])/(2*t) else rep(0,n[j])
    ct <- measure[,1]*a[3]+measure[,3]*a[1]
    ch <- measure[,2]*a[3]+measure[,4]*a[1]
    ca <- measure[,1]*a[4]+measure[,3]*a[2]
    cross <- if (t>0) cbind(ct,ch,ca,ch-ca)/(2*t) else matrix(0,n[j],4L)
    y[i, ] <- cbind(base,h,amount,h-amount,cross,measure)
    w[i, ] <- matrix(rep(c(rep(1,4),rep(t,4),rep(1,4))/n[j],each=n[j]),nrow=n[j])
  }
  for (col in 1:12) {
    active <- w[,col]>0
    keep <- colSums(abs(d[active, ,drop=FALSE]))>0
    test <- lm.wfit(d[active,keep,drop=FALSE],y[active,col],w[active,col])
    stopifnot(test$rank==sum(keep))
    direct <- test$coefficients[seq_along(variables)]
    rows[[length(rows)+1L]] <- data.frame(model,component=all_components[col],feature=variables,
                                 direct,observed=fit[,col],error=abs(direct-fit[,col]))
  }
}
share <- array_from_file(rng$uniform(.05,.6,length(n)))[window]
v[,2] <- v[,1]*share
v[,4] <- v[,3]*share
zero <- composition_fit(colSums(composition_moments(v,design)),"common")
values <- dplyr::bind_rows(rows)
write_precise(values,"verification/external/53_explicit_amount.tsv")
print(aggregate(error~component,values,max))
stopifnot(max(values$error)<=1e-8,max(abs(zero[,c(4,8)]))<=1e-9)
