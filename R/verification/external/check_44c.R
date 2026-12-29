# Rscript verification/external/check_44c.R
# Exact comparisons including the segment row key. Site means in the
# historical output were serialized at 15 and 10 significant digits.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "44_valleys/tables"
original <- "../investigations/valleys/results"
old <- read_parquet(file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/valleys/regions.parquet"))
regions <- readRDS(file.path(tables,"regions.rds"))
values <- c("site_mean","pmeth")
ev <- list(compare_tables(regions,old,"segmented",numeric_fields=values,rtol=1e-14))
for (file in c("region_counts.tsv","long_low.tsv.gz")) {
  ev[[file]] <- compare_tables(file.path(tables,file),file.path(original,file),file,
                               numeric_fields=if (file=="region_counts.tsv") character() else values,
                               rtol=5.01e-10)
}
manifest <- read_tsv(file.path(tables,"segments_all.tsv"))
old_manifest <- read_tsv(file.path(original,"segments_all.tsv"))
ev$bytes <- compare_tables(manifest[c("file","md5")],old_manifest[c("file","md5")],"segment_file_md5")
save_comparison(do.call(rbind,ev),"verification/external/44c.tsv")
