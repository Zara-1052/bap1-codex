# Rscript verification/external/check_57g.R
source("verification/core/compare.R")
source("57_em/strand_model.R")
ref <- "../investigations/em_strands/results"
keys <- list(plasmid=c("pad","field"),plasmid_pools=c("sample","pad"),
             plasmid_data=c("sample","pad","base0"))
# The original least-squares solve uses SVD. R uses QR. Allow 1e-10
# percentage points for accumulated roundoff across 173 observations.
# All library labels, sites and read totals are exact.
checks <- lapply(names(keys),function(name) {
  path <- paste0(name,".tsv",if (name=="plasmid_data") ".gz" else "")
  x <- read_tsv(file.path(em_tables,path))
  y <- read_tsv(file.path(ref,path))
  fields <- setdiff(names(y),c(keys[[name]],"dyads","forward_calls","reverse_calls",
                               "plus_n","minus_n","intercept"))
  stopifnot(!anyDuplicated(x[keys[[name]]]),!anyDuplicated(y[keys[[name]]]))
  if (name=="plasmid") {
    i <- match(paste(y$pad,y$field),paste(x$pad,x$field))
    stopifnot(all(sign(as.matrix(x[i,c("effect","lo","hi")]))==sign(as.matrix(y[c("effect","lo","hi")]))))
  }
  compare_tables(x,y,name,keys[[name]],fields,1e-10)
})
save_comparison(do.call(rbind,checks),"verification/external/57g.tsv")
