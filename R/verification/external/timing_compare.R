# Two independent checks. Replayed outputs must round to the recorded
# precision. R and Python use different summation orders, least-squares
# solvers and inverse-t algorithms. Allow 2e-10 + 1e-11 relative on
# unrounded fits (df and 95% limits included), 2e-12 on raw ratios.
# Exact signs on fitted contrasts and limits, counts, masks and labels.
source("verification/core/compare.R")
source("87_activity_history/history_counts.R")
data.table::setDTthreads(1L)
audit <- "../reviews/opus_audit/astra_timing"
raw <- "verification/external/iterations/87t"
first <- file.path(audit,"results")
last <- file.path(audit,"verify/results")
audited <- file.path(raw,"audits2")
resampled <- file.path(raw,"resampling2")
ac_table <- function(id) read_tsv(file.path(history_tables,paste0(id,".tsv")))
compare_timing <- function(name,folder,original,keys,x=ac_table(name),digits=6L,
                           exact=character(),atol=2e-10) {
  path <- paste0(name,".tsv")
  y <- read_tsv(file.path(folder,path))
  recorded <- read_tsv(file.path(original,path))
  stopifnot(!anyDuplicated(y[keys]),!anyDuplicated(x[keys]))
  printed <- y
  real <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c(keys,exact))
  for (f in real) {
    valid <- !is.na(y[[f]])
    printed[[f]][valid] <- as.numeric(sprintf(paste0("%.",digits,"g"),y[[f]][valid]))
  }
  signs <- intersect(real,c("delta","lo","hi","kappa_diff","diff","z_lo","z_hi","t_lo","t_hi",
                 "interaction","adult","P12","adult_lo","adult_hi","int_lo","int_hi",
                 "boot_lo","boot_hi","kappa_diff_hi","kappa_diff_lo"))
  by_keys <- function(d) do.call(paste,d[keys])
  ix <- match(by_keys(x),by_keys(y))
  for (f in signs) if (any(sign(x[[f]])!=sign(y[[f]][ix]),na.rm=TRUE)) stop(name," sign ",f)
  rbind(compare_tables(x,y,paste(name,"replay"),keys,real,atol,1e-11),
        compare_tables(printed,recorded,paste(name,"archive"),keys,real,0,4e-16))
}
