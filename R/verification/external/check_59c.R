# Rscript verification/external/check_59c.R
# Counts and arm masks exact. The independent reference exports 10
# significant digits, i.e. at most 5e-10 relative rounding. First
# compare to the unrounded model calculations to 2e-10 points, then
# allow that export rounding separately. For genomic fractions use 2e-15.
source("verification/core/compare.R")
source("59_masking/visible_panels.R")
data.table::setDTthreads(1L)
old <- "../investigations/masking/results"
replay <- "verification/external/iterations/59"
panels <- readRDS(file.path(mask_tables,"panels.rds"))
checks <- list()
checks$groups <- compare_tables(as.data.frame(panels),read_parquet(file.path(replay,"panels.parquet")),
                         "selected groups")
checks$coverage <- compare_tables(file.path(mask_tables,"coverage.tsv"),file.path(old,"coverage.tsv"),
                         "base coverage","panel",c("unmasked401","unmasked1001","unmasked_flank"),2e-15)
keys <- c("panel","selection","grid","region","mark")
effects <- read_tsv(file.path(mask_tables,"cg_effects.tsv.gz"))
numeric <- setdiff(names(effects),c(keys,"n","n_all","n_chr"))
ref <- read_parquet(file.path(replay,"cg_effects.parquet"))
checks$full <- compare_tables(effects,ref,"full precision",keys,numeric,2e-10)
checks$text <- compare_tables(effects,file.path(old,"cg_effects.tsv.gz"),"reported precision",keys,numeric,2e-10,5e-10)
fields <- c("adult","adult_lo","adult_hi","chr_lo","chr_hi","P12","age_interaction")
directions <- function(x) {
  d <- x[c(keys,fields)]
  d[fields] <- lapply(d[fields],function(y) as.integer(y>1e-6)-as.integer(y< -1e-6))
  d
}
checks$direction <- compare_tables(directions(effects),directions(ref),"direction",keys)
save_comparison(do.call(rbind,checks),"verification/external/59c.tsv")
