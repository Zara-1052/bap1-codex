# Rscript verification/external/check_48d.R
# Ten-digit tables. Allow up to 2e-9 percentage points for weighted
# accumulation and t quantiles. All mass eligibility, labels and signs
# of point and interval results are discrete checks.
source("verification/core/compare.R")
old <- "../investigations/inside_genes/results"
tables <- Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables")
key <- c("program","scope")
keys <- list(alternatives="landmark",support=c(key,"selection","arm","mode"),
  pools=c(key,"arm","sample_id"),disjoint=c(key,"split","contrast","stage","form"),
  effects=c(key,"selection","contrast","stage","form"))
ev <- list()
for (tag in names(keys)) {
  file <- paste0("four_",tag,if (tag=="support") ".tsv" else ".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(old,file))
  id <- keys[[tag]]
  stopifnot(!anyDuplicated(x[id]),!anyDuplicated(y[id]))
  exact <- c(id,"chrom","center","isolated","far","alt_ac","landmarks","n_with_share",
             "offset","eligible","positive_weights","observation_sum")
  decimal <- setdiff(names(y),exact)
  for (field in intersect(decimal,c("value","chr_lo","chr_hi","pool_lo","pool_hi","b1","b2"))) {
    x[[paste0(field,"_sign")]] <- sign(x[[field]])
    y[[paste0(field,"_sign")]] <- sign(y[[field]])
  }
  ev[[tag]] <- compare_tables(x,y,tag,id,decimal,atol=2e-9,rtol=5.1e-10)
}
save_comparison(do.call(rbind,ev),file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"48d.tsv"))
