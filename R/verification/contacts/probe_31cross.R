# Inspect stored permutation records and installed package operations.
# None of the historical settings text is evaluated.
suppressPackageStartupMessages({library(regioneR);library(regioneReloaded)})
root <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs")
files <- list.files(root,pattern="_permtest[.]rds$",recursive=TRUE,full.names=TRUE)
for (path in files) {
    object <- readRDS(path)
    cat("\nFILE",basename(path),"\n")
    print(slotNames(object))
    p <- object@parameters
    print(names(p))
    print(vapply(p,length,1L))
    print(p[intersect(names(p),c("sampling","fraction","min_sampling","ranFUN","evFUN","ntimes","adj_pv_method"))])
    for (k in c("Alist","Blist","universe")) {
        if (length(p[[k]])) {
            cat(k,"class",class(p[[k]]),"head\n")
            print(head(p[[k]],2L))
            if (is.character(p[[k]])) {
                expression <- parse(text=p[[k]],keep.source=FALSE)
                print(all.names(expression,unique=TRUE))
            }
        }
    }
    print(names(object@multiOverlaps))
    print(head(object@multiOverlaps[[1L]],2L))
    print(names(object@matrix))
}
ns <- asNamespace("regioneReloaded")
print(ls(ns))
for (key in c("makeCrosswiseMatrix","crosswisePermTest","multiPermTest","create_matrix",
      "chooseHclustMet","plotCrosswiseMatrix","plotCrosswiseDimRed","getMultiEvaluation")) {
    if (!exists(key,envir=ns)) next
    cat("\nFUNCTION",key,"\n")
    cat(deparse(get(key,ns)),sep="\n")
}
