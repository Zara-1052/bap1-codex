# Rscript verification/external/check_54jk.R
# Exact counts, denominator, eligibility, oriented context and fragment
# decisions. 1e-14 for near-unit quotients, 1e-11 for standardized scores
# and 1e-8 percentage points for least squares, as in 53.
source("verification/core/compare.R")
data.table::setDTthreads(1L)
checks <- list()
for (panel in c("prefix","quarter","late","final")) for (name in
     c("counts","blocks","fragments","spike","positive","spike_slopes")) {
  tag <- paste0("gu_",name,"_",panel)
  path <- paste0(tag,".tsv",if (name=="positive") ".gz" else "")
  x <- read_tsv(file.path("54_tissue/tables",path))
  y <- read_tsv(file.path("../investigations/sequence/results",path))
  key <- c("run",switch(name,counts=c("name","block","reverse"),blocks=c("name","block","cg"),
       fragments=c("name","cg"),spike=c("name","cg","method"),
       positive=c("pos0","reverse"),spike_slopes=c("weight","model","feature")))
  numeric <- switch(name,counts="reported",blocks=c("reported","fraction"),
    fragments=c("mean","median","reported"),spike=c("fraction","reported"),
    positive=setdiff(names(y),c("pos0","reverse","dyad","kept","opportunities","material","genotype",
        "run","rep","context","dyad_context")),spike_slopes="value")
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  tol <- switch(name,positive=1e-11,spike_slopes=1e-8,1e-14)
  checks[[tag]] <- compare_tables(x,y,tag,key,numeric,atol=tol)
  if (name=="spike_slopes") {
    both <- merge(x,y,by=key)
    stopifnot(!any(sign(both$value.x)!=sign(both$value.y) & abs(both$value.y)>tol))
  }
}
save_comparison(do.call(rbind,checks),"verification/external/54jk.tsv")
