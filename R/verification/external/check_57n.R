# Rscript verification/external/check_57n.R
source("verification/external/em_tests.R")
source("57_em/profile_scale.R")
blocks <- readRDS(file.path(em_tables,"projection_blocks.rds"))
training <- readRDS(file.path(em_tables,"training_scales.rds"))
# Verify each exclusion against direct refits of the retained R products.
# Coefficients and moment ratios use 1e-9 absolute and 1e-10 relative.
for (screen in names(blocks)) for (k in 1:19) {
  bg <- blocks[[screen]]$background
  b <- training[[screen]]
  for (drop in 0:19) {
    keep <- setdiff(1:19,c(k,drop))
    x <- apply(bg[,,keep],c(1,2),sum)
    a <- solve(x[1:7,1:7],x[1:7,8:11])[2,]
    p <- (x[9,10]+x[8,11])/(2*x[8,10])
    stopifnot(abs(p-b$profile[1+drop,k])<1e-9,
              abs(sum(a[c(2,4)])/sum(a[c(1,3)])-b$A[1+drop,k])<1e-9)
  }
}
cat("Verified all",length(blocks)*19*20,"training and omission combinations\n")
checks <- lapply(c("ratios","scales"),function(name)
  em_test(name,NULL,c("group","stat"),1e-9,1e-10,directions=c("value","estimate","lo","hi","batch1","batch2")))
save_comparison(do.call(rbind,checks),"verification/external/57n.tsv")
