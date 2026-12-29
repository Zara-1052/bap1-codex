# Rscript verification/contacts/check_66r3_boot.R
# Recreate two complete xy bootstrap samples in the R random order,
# and individually estimate the median regression with BR and FN.
source("verification/contacts/compare.R")
suppressPackageStartupMessages(library(quantreg))
d <- readRDS("66_noncg/tables/legacy58/residuals.rds")
d <- d[is.finite(Fold) & is.finite(cg_mc_log2fc)]
x <- cbind(1,d$cg_mc_log2fc)
y <- d$Fold
set.seed(2026L)
s <- matrix(sample(nrow(x),2L*nrow(x),replace=TRUE),nrow(x),2L)
print(system.time(two <- boot.rq(x,y,tau = .5,R = 2L,U = s)$B))
print(two,digits=17)
rows <- rbindlist(lapply(1:2,function(i) {
    ids <- s[,i]
    br <- rq.fit.br(x[ids,],y[ids],tau = .5)
    fn <- rq.fit.fnb(x[ids,],y[ids],tau = .5)
    data.table(draw = i,term = c("intercept","slope"),xy = two[i,],br = br$coefficients,fn = fn$coefficients)
}))
print(rows,digits=17)
write_precise(rows,"verification/contacts/66r3_boot_probes.tsv")
stopifnot(all(is.finite(rows$xy)),max(abs(rows$xy - rows$br)) < 1e-6)
