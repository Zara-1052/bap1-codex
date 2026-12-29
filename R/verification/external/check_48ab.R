# Rscript verification/external/check_48ab.R
# Check coding bases independently of source ordering and then the
# interval layout in sorted order. Per-region fractions use binary64
# summation over the same dyads. Require exact labels, counts and missing
# observations, with at most 1e-10 percentage points for summation.
source("verification/core/compare.R")
source("shared/formats.R")
source("48_inside_genes/gene_pieces.R")
tables <- Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables")
old <- "../investigations/inside_genes/results"
poly <- "../investigations/polycomb/results"
m <- read_tsv(file.path(poly,"methyl_keys_sources.tsv"))
for (i in seq_len(nrow(m)))
  stopifnot(digest::digest(file=file.path(poly,m$file[i]),algo="sha256")==m$sha256[i])
x <- readRDS(file.path(tables,"coding_pieces.rds"))
y <- subset(read_tsv(file.path(poly,"coding_segments.tsv.gz")),scope=="coding")
names(y)[names(y)=="id"] <- "ensembl"
ev <- list(pieces=compare_tables(x,y[names(x)],"coding",names(x)))
file <- "four_coordinates.tsv.gz"
a <- read_tsv(file.path(tables,file))
b <- read_tsv(file.path(old,file))
ev$bed <- compare_tables(a,b,"membership",c("part","chrom","start","end","landmark"))
stopifnot(!anyDuplicated(a[c("part","chrom","start","end","landmark")]))
ev$order <- compare_tables(a[c("chrom","start","end")],b[c("chrom","start","end")],"position")
x <- readRDS(file.path(tables,"four_dna.rds"))
y <- read_parquet(file.path(old,"four_dna.parquet"))
ev$measure <- compare_tables(x,y,"DNA",c("scope","landmark"),pool_columns,atol=1e-10)
ev$rows <- compare_tables(x[c("scope","landmark")],y[c("scope","landmark")],"stored_order")
save_comparison(do.call(rbind,ev),file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"48ab.tsv"))
