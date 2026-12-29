# Direction checks use exact discrete support, array shape, coordinates
# and counts. Tolerances are zero for all stored single precision arrays.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
direction_root <- "56_direction"
direction_ref <- "../investigations/direction/results"
direction_cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/direction")
direction_arrays <- function(tag,actual,archive) {
  stopifnot(setequal(names(actual),names(archive)))
  do.call(rbind,lapply(names(archive),function(name) {
    a <- actual[[name]]
    b <- archive[[name]]
    stopifnot(identical(dim(a),dim(b)),length(a)==length(b))
    masks <- xor(is.na(a),is.na(b))
    at <- which(masks | (!is.na(a) & a!=b))
    error <- if (length(at) && is.numeric(a)) max(abs(a[at]-b[at]),na.rm=TRUE) else 0
    i <- if (!length(at)) NA_integer_ else at[1]
    data.frame(table=tag,field=name,entries=length(a),missing=sum(is.na(b)),
           missing_changes=sum(masks),different=length(at),max_error=error,at=i,
           actual=as.character(a[i]),expected=as.character(b[i]))
  }))
}
write_arrays <- function(parts,label) {
  evidence <- dplyr::bind_rows(parts)
  write_precise(evidence,paste0("verification/external/",label,"_arrays.tsv"))
  print(colSums(evidence[c("entries","missing","missing_changes","different")]))
  if (any(evidence$different)) {
    print(head(evidence[evidence$different>0, ]))
    stop("Different entries in ",label)
  }
}
