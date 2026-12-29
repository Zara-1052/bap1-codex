# Nested weights stored in the Parquet reference are unpacked by both
# arm and original order. Keep the fit → site key for extreme differences.
check_state_weights <- function(prefix,label="fit_id",fields=c("i","j","wi","wj")) {
  measured <- read61(paste0(prefix,".rds"))
  reference <- read61(paste0(prefix,".parquet"),archived61)
  tags <- do.call(paste,c(reference[label],sep="/"))
  stopifnot(identical(names(measured),tags),!anyDuplicated(tags))
  checks <- list()
  for (field in fields) {
    obs <- lapply(measured,"[[",field)
    old <- reference[[field]]
    stopifnot(all(lengths(obs)==lengths(old)))
    flatten <- function(x) data.frame(value=unlist(x,use.names=FALSE))
    name <- paste(prefix,field)
    checks[[field]] <- check61(name,flatten(obs),flatten(old),fitted=TRUE)
    mismatch <- as.integer(checks[[field]]$example_key)
    if (!is.na(mismatch)) {
      k <- findInterval(mismatch-1L,c(0,cumsum(lengths(obs))))
      checks[[field]]$example_key <- paste(tags[k],mismatch-c(0,cumsum(lengths(obs)))[k])
    }
  }
  do.call(rbind,checks)
}
