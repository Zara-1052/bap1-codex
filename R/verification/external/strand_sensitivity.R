source("verification/core/compare.R")
source("58_evoc/paired_assays.R")
data.table::setDTthreads(1L)
review <- "../investigations/evoc_strands/results"
raw <- "verification/external/iterations/58"
selection_hash <- function(index,sign) {
  buffer <- as.integer(rbind(index-1L,as.integer(sign)))
  digest::digest(writeBin(buffer,raw(),size=4L,endian="little"),algo="sha256",serialize=FALSE)
}
# Raw captures retain floating point values before export. The archived
# TSV was independently reproduced byte for byte after decompression.
# Ratios and jackknife means use 1e-9 points plus 1e-11 relative for
# weight totals. Products in squared and cubed points use a separate
# bound supplied by the caller.
sensitivity_test <- function(name,stage,keys,atol=1e-9,exact=character(),rtol=1e-11) {
  folder <- file.path(raw,stage)
  path <- paste0(name,".tsv",if (file.exists(file.path(review,paste0(name,".tsv.gz")))) ".gz" else "")
  file_hash <- function(f) {
    if (!endsWith(f,".gz")) return(tools::md5sum(f)[[1]])
    con <- gzfile(f,"rb")
    on.exit(close(con))
    digest::digest(readBin(con,"raw",5e7),algo="sha256",serialize=FALSE)
  }
  stopifnot(file_hash(file.path(review,path))==file_hash(file.path(folder,path)))
  candidate <- read_tsv(file.path(evoc_tables,path))
  ref <- read_parquet(file.path(folder,paste0(name,".parquet")))
  stopifnot(!anyDuplicated(candidate[keys]),!anyDuplicated(ref[keys]))
  id <- c(keys,exact,"sex","screen","n","strong","training","chrom","positive","depth","eligible","minimum_n",
              "dyads","genes","common","shared_strata","plus","minus","low")
  real <- setdiff(names(ref)[vapply(ref,is.numeric,TRUE)],id)
  label <- function(x) do.call(paste,c(x[keys],list(sep="|")))
  j <- match(label(candidate),label(ref))
  stopifnot(!anyNA(j))
  for (field in intersect(real,c("value","lo","hi","pool_lo","pool_hi","delta"))) {
    diff <- which(sign(candidate[[field]])!=sign(ref[[field]][j]))
    if (length(diff)) {print(candidate[head(diff),]);stop(name," change of sign in ",field)}
  }
  compare_tables(candidate,ref,name,keys,real,atol,rtol)
}
