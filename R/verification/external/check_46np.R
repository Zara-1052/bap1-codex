# Rscript verification/external/check_46np.R
# Require exact counts, above-threshold decisions and keys. The summaries
# were printed at 10 digits. Allow 2e-10 points absolute for independently
# accumulated means and t or genomic interval differences.
source("verification/core/compare.R")
data.table::setDTthreads(2L)
tables <- "46_ring_dna/tables"
ref <- "../investigations/ring_dna/results"
group <- c("panel","ring","sensitivity","activity","category","ring_ref","activity_ref")
normal <- c("panel","reference","rule")
keys <- list(activity_contrasts=c(group,"region","mark"),activity_risks=c(group,"event"),
             activity_profiles=c(group,"feature"),group_interaction=c("panel","spec","metric","region","group","mark"),
             group_summits=c("panel","row"),normal_features=c("panel","row"),
             normal_overlap=c(normal,"category"),normal_effects=c(normal,"region","group","mark"))
exact <- c("chrom","center","row","n","n_chr","centers","n_ref","n_est","n_event","ref_event",
           "active","ac_loss","young_active","N_core","N_flank",paste0("n",1:4))
ev <- list()
for (name in names(keys)) {
  file <- paste0(name,if (name=="normal_overlap") ".tsv" else ".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  for (key in intersect(c("ring_ref","activity_ref"),names(y))) {
    stopifnot(all(is.na(x[[key]])|x[[key]]==""|x$category!="group"),
              all(is.na(y[[key]])|y[[key]]==""|y$category!="group"))
    x[[key]][x$category=="group"] <- "no_comparison"
    y[[key]][y$category=="group"] <- "no_comparison"
  }
  stopifnot(!anyDuplicated(x[keys[[name]]]),!anyDuplicated(y[keys[[name]]]))
  fields <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c(exact,keys[[name]]))
  ev[[name]] <- compare_tables(x,y,name,keys[[name]],fields,atol=2e-10,rtol=5.1e-10)
}
save_comparison(do.call(rbind,ev),"verification/external/46np.tsv")
