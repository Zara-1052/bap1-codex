source("56_direction/paired_counts.R")
source("verification/core/compare.R")
data.table::setDTthreads(1L)
original_direction <- "../investigations/direction/results"
direction_checks <- "verification/external/iterations/56"
direction_hash <- function(...) {
  x <- cbind(...)
  digest::digest(writeBin(as.integer(t(x)),raw(),size=4L,endian="little"),
                 algo="sha256",serialize=FALSE)
}
# The raw comparison retrieves only the ordered input decisions and
# doubles absent from the rounded output. Check the original release
# along with it. The calling check defines keys, exact fields and bounds.
direction_file <- function(name,stage,keys,atol=0,rtol=0,exact=character(),signed=character(),
                           folder=direction_tables,adjust=NULL) {
  file <- paste0(name,".tsv")
  if (file.exists(file.path(original_direction,paste0(file,".gz")))) file <- paste0(file,".gz")
  a <- read_tsv(file.path(folder,file))
  b <- if (is.null(stage)) read_tsv(file.path(original_direction,file)) else
    read_parquet(file.path(direction_checks,stage,paste0(name,".parquet")))
  if (!is.null(adjust)) {
    a <- adjust(a)
    b <- adjust(b)
  }
  if (anyDuplicated(a[keys]) || anyDuplicated(b[keys])) {
    print(head(a[duplicated(a[keys]),keys]))
    print(head(b[duplicated(b[keys]),keys]))
    stop(name," repeated key")
  }
  for (key in keys) if (!is.numeric(a[[key]]) || !is.numeric(b[[key]])) {
    a[[key]] <- as.character(a[[key]])
    b[[key]] <- as.character(b[[key]])
  }
  identify <- function(d) do.call(paste,c(d[keys],sep="|"))
  j <- match(identify(a),identify(b))
  if (anyNA(j)) {print(head(a[is.na(j),keys]));stop(name," missing row")}
  for (field in signed) {
    idx <- which(sign(a[[field]])!=sign(b[[field]][j]))
    if (length(idx)) {
      print(head(a[idx,c(keys,field)]))
      print(head(b[j[idx],c(keys,field)]))
      stop(name," unexpected numerical sign at ",field)
    }
  }
  quantitative <- setdiff(names(b)[vapply(b,is.numeric,TRUE)],c(keys,exact))
  compare_tables(a,b,name,keys,quantitative,atol,rtol)
}
