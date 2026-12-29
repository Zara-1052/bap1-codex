# Verification only. Reference numeric columns retain full precision.
source("verification/core/compare.R")
source("56_strand_audit/audit_inputs.R")
audit_reference <- "../reviews/strand_audit/results"
replay <- "verification/external/iterations/56sa"
# The two numeric libraries use different accumulation orders. The
# absolute error bound is 1e-9 for ordinary and logistic slopes and
# 1e-11 relative for large weighted sums. Never apply this to counts.
audit_table <- function(name,keys,discrete=character(),folder=strand_tables,ref=audit_reference,
                        archived=name,atol=1e-9,rtol=1e-11) {
  x <- read_tsv(file.path(folder,paste0(name,".tsv")))
  y <- read_tsv(file.path(ref,paste0(archived,".tsv")))
  stopifnot(!anyDuplicated(x[keys]),!anyDuplicated(y[keys]))
  numeric <- setdiff(names(y),c(keys,discrete))
  out <- compare_tables(x,y,name,keys,numeric,atol,rtol)
  if ("estimate" %in% names(y)) {
    ids <- function(x) do.call(paste,c(x[keys],sep="|"))
    positions <- match(ids(x),ids(y))
    stopifnot(!anyNA(positions))
    for (term in c("estimate","lo","hi")) {
      changed <- which(sign(x[[term]])!=sign(y[[term]][positions]))
      if (length(changed)) {
        print(data.frame(x[changed,keys],computed=x[[term]][changed],reference=y[[term]][positions[changed]]))
        stop("Sign or interval decision differs under ",name)
      }
    }
  }
  out
}
