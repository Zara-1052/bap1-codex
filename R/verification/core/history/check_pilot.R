# Rscript verification/core/history/check_pilot.R
# The former two helper definitions were not called in wgbs.py.
# Check the same indexed totals against 40e and the earlier comparison
# of its arrays to the live publication. Exact counts. Allow 1e-10
# for recovering the pooled evoC fraction with one integer sum.
source("shared/precision.R")
old <- readRDS("40_spatial/panels/wgbs.rds")$library
new <- readRDS("40_spatial/historical/indexed_totals.rds")
stopifnot(identical(dim(old),dim(new)))
limit <- c(0,0,1e-10)
tests <- lapply(1:3,function(j) {
    delta <- abs(old[,,j,]-new[,,j,])
    idx <- which.max(delta)
    at <- arrayInd(idx,dim(delta))
    data.frame(field=c("depth","modified","expected")[j],cells=length(delta),
        failures=sum(delta>limit[j]),max_difference=max(delta),tolerance=limit[j],
        library=at[1,1],band=at[1,2],peak=at[1,3])
})
check <- do.call(rbind,tests)
write_precise(check,"verification/core/history/pilot_revisions.tsv")
print(check)
stopifnot(all(check$failures==0))
