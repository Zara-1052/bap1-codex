# Rscript verification/external/check_80a.R
# Ordered bincount and rowsum use binary64 in position order.
# Require identical results, including zeros and missing measurements.
source("shared/formats.R")
source("verification/core/compare.R")
work <- file.path(Sys.getenv("BAP1_DISCORD_REF"),"regional")
x <- as.data.frame(readRDS("80_discordance/tables/regional_CG.rds"))
checks <- lapply(paste0("chr",1:19),function(chr) {
  d <- read_parquet(file.path(work,paste0(chr,".parquet")))
  compare_tables(x[x$chrom==chr, ],d,chr)
})
save_comparison(do.call(rbind,checks),"verification/external/80a_rebuilt.tsv")
