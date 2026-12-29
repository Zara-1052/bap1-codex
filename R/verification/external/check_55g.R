# Rscript verification/external/check_55g.R
# Exact eligibility, retained mass, calls and replicate denominators.
# Allow 1e-9 absolute plus 1e-11 relative for weighted sums and effective
# sizes accumulated across large bins. Test signs on DNA estimates.
source("verification/core/compare.R")
tables <- "55_regulatory/tables"
old <- "../investigations/regulatory_dna/results"
data.table::setDTthreads(1L)
base <- c("split","source","depth","age")
set <- c(base,"design","weight")
keys <- list(membership=base,counts=c(set,"arm"),omitted=set,
             assignments=c(set,"arm"),estimates=c(set[-1],"arm","endpoint"))
evidence <- list()
for (key in names(keys)) {
  file <- paste0("replication",if (key=="estimates") "" else paste0("_",key),
                      if (key %in% c("membership","omitted")) ".tsv" else ".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(old,file))
  fields <- keys[[key]]
  stopifnot(!anyDuplicated(x[fields]),!anyDuplicated(y[fields]))
  continuous <- switch(key,counts="effective",assignments=setdiff(names(x),fields),
                       estimates=setdiff(names(x),fields),character())
  evidence[[key]] <- compare_tables(x,y,key,fields,continuous,1e-9,1e-11)
  if (key=="estimates") {
    a <- subset(x,endpoint %in% c("p12_WT","adult_WT","p12_effect","adult_effect","interaction","M","H"))
    b <- subset(y,endpoint %in% c("p12_WT","adult_WT","p12_effect","adult_effect","interaction","M","H"))
    a[continuous] <- lapply(a[continuous],sign)
    b[continuous] <- lapply(b[continuous],sign)
    evidence$directions <- compare_tables(a,b,"directions",fields)
    raw <- read_tsv(file.path(tables,"gain_quadratic_main_effects.tsv.gz"))
    r <- subset(raw,mode=="core" & model=="raw" & endpoint=="total_adult")
    q <- subset(x,source=="pooled" & weight=="raw" & age=="gain" &
                   design=="difference" & endpoint=="adult_effect")
    q$arm <- c(KR="case",Ac="other",KR_minus_Ac="difference")[q$arm]
    evidence$pooled <- compare_tables(q[c("arm","value")],r[c("arm","value")],"earlier","arm","value",1e-9)
  }
}
save_comparison(do.call(rbind,evidence),"verification/external/55g.tsv")
