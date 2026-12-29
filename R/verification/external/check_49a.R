# Rscript verification/external/check_49a.R
# Verify the original roster, file identities, intervals, dyad reuse
# and measured 3–10 kb tile panel. Direct reductions compared at 1e-10
# points, well inside the original 1e-8 bound for the alternate sum.
source("verification/core/compare.R")
source("shared/formats.R")
source("48_inside_genes/gene_pieces.R")
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
ref <- "../investigations/four_dna/results"
poly <- "../investigations/polycomb/results/rebalance"
sources <- read_tsv(file.path(ref,"sources.tsv"))
actual <- file.path("..",sources$path)
digest_file <- function(file) digest::digest(file=file,algo="sha256")
records <- data.frame(path=sources$path,bytes=file.size(actual),
                      sha256=unname(vapply(actual,digest_file,character(1))))
ev <- list(originals=compare_tables(records,sources,"inputs"))
tiles <- read_tsv(file.path(tables,"flank_membership.tsv.gz"))
key <- c("landmark","chrom","start","end","offset","side","valid")
old <- read_parquet(file.path(poly,"flank_tiles_3_10.parquet"),columns=key)
ev$tiles <- compare_tables(tiles[key],old,"flank_membership",c("landmark","offset"))
x <- readRDS(file.path(tables,"tile.rds"))
y <- read_parquet(file.path(ref,"tile.parquet"))
ev$profile <- compare_tables(x,y,"tile",numeric_fields=pool_columns,atol=1e-10)
ev$summary <- compare_tables(file.path(tables,"raw_check.tsv"),file.path(ref,"raw_check.tsv"),
                             "raw",c("chrom","part"),"max_error",atol=1e-10)
log <- readLines("../investigations/four_dna/logs/inputs.log")
lines <- grep("shared window/tile",log,value=TRUE)
shared <- data.frame(chrom=sub(" .*","",lines),center_tile=as.numeric(sub(".*window/tile ([0-9]+).*","\\1",lines)),
                     distant_tile=as.numeric(sub(".*distant/tile ","",lines)))
ev$reuse <- compare_tables(file.path(tables,"overlap.tsv"),shared,"overlap","chrom")
save_comparison(do.call(rbind,ev),file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49a.tsv"))
