# Rscript verification/external/check_45yz.R
# Source chromosome sums are rounded at 13 digits, with a small
# absolute allowance for up to 110k operations on 32-bit observations.
# Summary tables use ten digits. Sign/interval decisions remain exact.
source("verification/core/compare.R")
tables <- "45_acquisition/tables"
ref <- "../investigations/acquisition/results"
common <- c("mode","arm","subset")
split <- c(common,"seven","old","P12_ref","adult_ref")
keys <- list(public_age_by_chrom=c(split,"chrom"),public_age_splits=split,
             public_age=c(common,"ref_arm","ref_group","measure"))
ev <- list()
for (name in names(keys)) {
  file <- paste0(name,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  sums <- name=="public_age_by_chrom"
  discrete <- c(keys[[name]],"n","n_min","n_max",if (sums) c("atac_gain","atac_loss","ub_gain","ring_gain","dyads","nref"))
  fields <- setdiff(names(y),discrete)
  if (!sums) for (field in intersect(c("value","lo","hi","adult","interaction","T_age","W_age"),fields)) {
    x[[paste0(field,"_direction")]] <- sign(x[[field]])
    y[[paste0(field,"_direction")]] <- sign(y[[field]])
  }
  stopifnot(!anyDuplicated(x[keys[[name]]]),!anyDuplicated(y[keys[[name]]]))
  ev[[name]] <- compare_tables(x,y,name,keys[[name]],fields,
       atol=if (sums) 5e-8 else 2e-10,rtol=if (sums) 5.1e-13 else 5.1e-10)
}
save_comparison(do.call(rbind,ev),"verification/external/45yz.tsv")
