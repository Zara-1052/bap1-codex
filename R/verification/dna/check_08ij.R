# Rscript verification/dna/check_08ij.R
# Compare the exact P20 memberships, gene-level calls and sample IDs.
# Eight and four pool means, t quantiles and high-minus-low contrasts
# use different summation orders. Allow 1e-10 points near zero and
# one last displayed digit (10 or 11 digits) elsewhere.
source("verification/core/compare.R")
ref <- "../investigations/counts/results"
tables <- "08_pool_models/tables"
checks <- list()
keys <- list(quintiles.tsv=c("design","group","method"),
   early_screen_membership.tsv.gz=c("panel","id"),
   early_screen_pools.tsv=c("panel","mark","group","sample_id"),
   early_screen_effects.tsv=c("panel","mark","group"))
for (name in names(keys)) {
  x <- read_tsv(file.path(tables,name))
  y <- read_tsv(file.path(ref,name))
  numeric <- switch(name,"quintiles.tsv"=c("m_mean","h_mean","s_mean"),
      "early_screen_pools.tsv"="level","early_screen_effects.tsv"=setdiff(names(y)[7:ncol(y)],"df"),character())
  stopifnot(!anyDuplicated(x[keys[[name]]]),!anyDuplicated(y[keys[[name]]]))
  checks[[name]] <- compare_tables(x,y,name,keys[[name]],numeric,atol=1e-10,
                         rtol=if (name=="quintiles.tsv") 1e-10 else 1e-9)
  if (name=="early_screen_effects.tsv") {
    decisions <- function(t) data.frame(t[keys[[name]]],lapply(t[c("delta","lo","hi","min_pair","max_pair")],sign),
                                      t[grep("^inside",names(t))]<.05,check.names=FALSE)
    checks$decisions <- compare_tables(decisions(x),decisions(y),"intervals_and_equivalence",keys[[name]])
  }
}
save_comparison(do.call(rbind,checks),"verification/dna/08ij.tsv")
