# 29_coding/section_29c11_direct_counts.R
# Which fragments support each summit, gene and block measurement?
# Unit    An autosomal paired fragment or one independently counted interval.
# Inputs  29c09 registered products, 29c10 intervals, local 20b BAP1_PAIR_DIR when applicable.
# Outputs 29_coding/tables/counts/ individual RDS files with the full site and gene count matrices.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c11_direct_counts.R

library(data.table)
setDTthreads(1L)
source("29_coding/fragment_counts.R")
out <- "29_coding/tables"
dir.create(file.path(out,"counts"),showWarnings=FALSE)
regions <- readRDS(file.path(out,"count_regions.rds"))
library_key <- fread(file.path(out,"libraries.tsv"),na.strings="NA")
sizes <- fread("04_reference/tables/sequence.tsv")
seqlengths_mm10 <- setNames(sizes$length,sizes$chrom)
pairs <- Sys.getenv("BAP1_PAIR_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_pairs"))
requested <- strsplit(Sys.getenv("BAP1_POLYCOMB_MARKS","early,adult,me1,ac,normal,k4,ring"),",",fixed=TRUE)[[1L]]
selected <- library_key[assay %in% requested]
keep <- Sys.getenv("BAP1_POLYCOMB_LIBRARY")
if (nzchar(keep)) selected <- selected[key %in% strsplit(keep,",",fixed=TRUE)[[1L]]]
stopifnot(nrow(selected)>0L)

# 29c11.1  Inspect the definitions before running the full set ----
# The count panels share the same eligible templates. Only
# the endpoint geometry differs. The optional ub stage was omitted
# from the historical final sequence and is labeled independently.
print(selected[,.(assay,key,rep,condition,age,sex,source,expected,extension)])
print(head(regions$sites))
print(head(regions$genes))
print(head(regions$blocks))

# 29c11.2  Count one registered library at a time ----
# Local BAM measurements use the full 20b reconstructed templates.
# The remaining physical inputs are retained paired fragments. Keep
# an explicit record of which branch was used when reading the file.
for (i in seq_len(nrow(selected))) {
  library <- selected[i]
  path <- library$path
  if (library$source=="20b") path <- file.path(pairs,paste0(library$key,".parquet"))
  if (!file.exists(path)) stop("Missing input ",path)
  if (library$source!="20b" && fingerprint(path)!=library$sha256)
    stop("Fragment hash differs for ",library$key)
  cat(format(Sys.time()),library$key,"source",library$source,"\n")
  result <- count_regions(path,library$expected,regions)
  result$sample <- library
  print(result$depths)
  print(result$checks)
  saveRDS(result,file.path(out,"counts",paste0(library$key,".rds")),compress="gzip")
  cat("Saved",library$key,"in",file.path(out,"counts"),"\n")
  gc()
}
