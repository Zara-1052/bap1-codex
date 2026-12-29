# Rscript verification/external/check_83a.R
# Require precise site and cell ordering, exact masses and all paired
# continuous outcomes. Each repeated CpG remains attached to its locus.
source("verification/core/compare.R")
source("83_local_chemistry/paired_bands.R")
data.table::setDTthreads(1L)
old <- "../investigations/discordance/results"
replay <- "verification/external/iterations/83"
all <- data.table::rbindlist(lapply(autosomes,function(chr)
  readRDS(file.path(paired_chromosomes,paste0(chr,".rds")))))
ref <- read_parquet(file.path(old,"cg_pairs.parquet"))
tests <- list(pairs=compare_tables(as.data.frame(all),ref,"within-site chemistry"))
ids <- c("chrom","fold","pair","strata","side")
tests$occurrences <- compare_tables(file.path(paired_chromosomes,"membership.tsv"),
                        file.path(replay,"paired.tsv"),"windows and matched CpGs",ids)
save_comparison(do.call(rbind,tests),"verification/external/83a.tsv")
