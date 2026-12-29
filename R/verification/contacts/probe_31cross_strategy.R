suppressPackageStartupMessages({library(regioneR);library(regioneReloaded)})
for (method in c("createUniverse","crosswiseMatrix","cleanCrosswiseMatrix","resampleRegions",
                 "permTest","numOverlaps","randomizeRegions","randomizeFastWithNoOverlappingControl",
                 "getMultiEvaluation","getHClust","getMatrix","plotCrosswiseMatrix","plotCrosswiseDimRed")) {
    cat("\nFUNCTION",method,"\n")
    for (space in c("regioneReloaded","regioneR")) {
        ns <- asNamespace(space)
        if (exists(method,envir=ns,inherits=FALSE)) cat(deparse(get(method,ns)),sep="\n")
    }
}
