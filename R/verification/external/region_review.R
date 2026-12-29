# Common paths for the independent 25 kb checks. The replays hold
# individual positions and estimates before 13-place TSV display.
source("verification/core/compare.R")
source("shared/retained_file.R")
source("85_region_review/regional_measurements.R")
data.table::setDTthreads(1L)
review <- "../reviews/synthesis_region_check"
tab <- file.path(review,"results")
old <- "../investigations/discordance/results"
proof <- "verification/external/iterations/85"
components <- file.path(proof,"components")
forecasts <- file.path(proof,"regional")
saved <- function(file) read_tsv(file.path(region_tables,file))
captured <- function(name,dir=components) read_parquet(file.path(dir,paste0(name,".parquet")))
# Recompute review diagnostics using the declared comparison rather
# than expecting an exact checksum of a machine-roundoff residual.
difference <- function(field,x,y,limit) {
  if (length(x)!=length(y) || any(xor(is.na(x),is.na(y)))) stop("Shape or missingness in ",field)
  delta <- abs(as.numeric(x)-as.numeric(y))
  high <- max(delta,na.rm=TRUE)
  if (high>limit) stop(field," mismatch at ",which.max(delta)," gap ",high)
  data.frame(field,n=length(x),missing=sum(is.na(x)),max_abs_difference=high,threshold=limit)
}

# Real-valued columns may acquire the final decimal display error
# at 13 significant digits. Count, key and decision columns stay exact.
review_tables <- function(name,keys,numbers,directory=forecasts,limit=1e-10) {
  x <- saved(paste0(name,".tsv"))
  y <- captured(name,directory)
  stopifnot(!anyDuplicated(x[keys]),!anyDuplicated(y[keys]))
  t <- read_tsv(file.path(tab,paste0(name,".tsv")))
  list(compare_tables(x,y,name,keys,numbers,limit),
       compare_tables(x,t,paste(name,"text"),keys,numbers,limit,5.01e-13))
}
