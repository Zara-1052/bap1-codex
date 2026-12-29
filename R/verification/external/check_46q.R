# Rscript verification/external/check_46q.R
# Historical trust-exact stopping uses max score <1e-6 and accepts unsuccessful
# exits up to 1e-5. Record each stop flag explicitly and without tolerance.
# Require 1e-6 point agreement on contrasts (source refit criterion) plus
# printed precision. Other coefficients and scaled support allow 1e-6 relative.
# Individual normalized weights must agree to 1e-8 absolute.
source("verification/core/compare.R")
source("shared/formats.R")
ref <- "../investigations/ring_dna/results"
tables <- "46_ring_dna/tables"
data.table::setDTthreads(1L)
key <- c("panel","comparison","select","evaluate","model")
ev <- list()
for (tag in c("support","balance","effects","members")) {
  if (tag=="members") {
    x <- readRDS(file.path(tables,"weights.rds"))
    y <- read_parquet(file.path(ref,"weights.parquet"))
  } else {
    file <- paste0("weights_",tag,if (tag=="support") ".tsv" else ".tsv.gz")
    x <- read_tsv(file.path(tables,file))
    y <- read_tsv(file.path(ref,file))
  }
  keys <- c(key,switch(tag,balance="predictor",effects="outcome",members="row_index",NULL))
  stopifnot(!anyDuplicated(x[keys]),!anyDuplicated(y[keys]))
  discrete <- c(keys,"n1","n0","n_cov","included","optimizer_ok","status")
  numeric <- setdiff(names(y),discrete)
  if (tag=="effects") {
    x$sign <- sign(x$difference)
    y$sign <- sign(y$difference)
  }
  ev[[tag]] <- compare_tables(x,y,tag,keys,numeric,atol=if (tag=="members") 1e-8 else 1e-6,
                               rtol=if (tag=="effects") 5.1e-10 else 1e-6)
  if (tag=="support") {
    paired <- merge(x,y,by=key,suffixes=c("_R","_archive"))
    changed <- subset(paired,status_R!=status_archive | optimizer_ok_R!=optimizer_ok_archive |
        abs(gradient_R-gradient_archive)>1e-6)
    data.table::fwrite(changed,"verification/external/46q_stops.tsv",sep="\t",na="NA")
  }
}
save_comparison(do.call(rbind,ev),"verification/external/46q.tsv")
