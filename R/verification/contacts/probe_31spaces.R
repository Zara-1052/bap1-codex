source("31_panels/historical/crosswise_inputs.R")
suppressPackageStartupMessages({library(regioneR);library(regioneReloaded)})
panels <- readRDS(file.path(out,"panels.rds"))
d <- fread(file.path(out,"recorded.tsv"))
cat(deparse(regioneR::joinRegions),sep="\n")
for (k in c("June","July6","July14S","September_A")) {
    query <- lapply(panels[[k]]$query,as_ranges)
    target <- lapply(panels[[k]]$target,as_ranges)
    a <- if (panels[[k]]$self) query else c(query,target)
    u <- createUniverse(a)
    expected <- d[archive==k & source==names(query)[1]]
    estimate <- expected[,.(source,target,n_query,n_target,mean,sd)]
    estimate[, effective:=n_query*as.numeric(n_target)/mean]
    available <- vapply(target,function(y)sum(countOverlaps(u,y)),0)
    estimate[, predicted := n_query*available[target]/length(u)]
    cat(k,"generated pool",length(u),"bases",sum(as.numeric(width(u))),"\n")
    print(head(estimate))
    print(c("stored merged length"=nrow(panels[[k]]$union)))
    if (k=="July6") print(unique(as.data.frame(u)[1:4,1:5]))
}
