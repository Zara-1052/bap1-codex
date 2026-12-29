# Verification only. Use exact identity except for named numerical fields.
source("verification/core/compare.R")
source("shared/precision.R")
nano_reference <- "../investigations/nanopore/results"
interval_fields <- c("value","lo","hi","split_lo","split_hi")
# Compare numeric and discrete fields separately. Keep even those
# threshold crossings where one value is near numerical zero.
compare_nano <- function(folder,file,keys,fields=character(),atol=0,rtol=0,label=file) {
  a <- read_tsv(file.path(folder,file))
  b <- read_tsv(file.path(nano_reference,file))
  stopifnot(!anyDuplicated(a[keys]),!anyDuplicated(b[keys]))
  check <- compare_tables(a,b,label,keys,fields,atol,rtol)
  check$sign_changes <- 0L
  check$largest_sign_change <- 0
  if (length(intersect(interval_fields,fields))) {
    align <- function(d) d[do.call(order,c(unname(d[keys]),list(method="radix"))),,drop=FALSE]
    x <- align(a)
    y <- align(b)
    for (field in intersect(interval_fields,fields)) {
      i <- which(sign(x[[field]])!=sign(y[[field]]))
      check$sign_changes[check$field==field] <- length(i)
      if (length(i)) {
        check$largest_sign_change[check$field==field] <- max(abs(x[[field]][i]),abs(y[[field]][i]))
        cat(label,field,"crossings",length(i),"\n")
        print(head(data.frame(x[i,keys,drop=FALSE],current=x[[field]][i],reference=y[[field]][i])))
      }
    }
  }
  check
}
# Check the grouped sums and the orientation of all reported intervals.
check_limits <- function(d) {
  stopifnot(all(is.finite(as.matrix(d[interval_fields]))),
    all(d$lo<=d$value+1e-10 & d$value<=d$hi+1e-10),
    all(d$split_lo<=d$value+1e-10 & d$value<=d$split_hi+1e-10))
}
