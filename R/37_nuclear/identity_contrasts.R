# A single column of within-library values for each comparison. Keep
# the biological design separate from the numerical order of the loci.
fit_libraries <- function(libraries,tracks) {
    fields <- setdiff(names(libraries),c("track","value"))
    ids <- unique(libraries[,..fields])
    ids[, design := .I]
    d <- ids[libraries,on = fields]
    stopifnot(!anyDuplicated(d,by = c("design","track")))
    wide <- dcast(d,design ~ track,value.var = "value")
    stopifnot(identical(wide$design,ids$design),all(tracks$track %in% names(wide)))
    inputs <- t(as.matrix(wide[,tracks$track,with = FALSE]))
    stopifnot(all(is.finite(inputs)),identical(rownames(inputs),tracks$track))
    effects <- as.data.table(identity_track_effects(inputs,tracks))
    effects[, design := rep(ids$design,length.out = .N)]
    stopifnot(!anyDuplicated(effects,by = c("design","mark","age")))
    ids[effects,on = "design"]
}
