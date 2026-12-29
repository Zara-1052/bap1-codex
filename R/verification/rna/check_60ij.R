# From research/R in mariner_env run   Rscript verification/rna/check_60ij.R
suppressPackageStartupMessages(library(Matrix))
source("verification/rna/check_table.R")
source("60_composition/atlas.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
x <- readRDS(file.path(out,"marker_tiles.rds"))
y <- read_parquet(file.path(retained_allc,"dyads/tiles.parquet"))
checks <- rbind(compare_sheet(x,y,"tiles",atol = 0,rtol = 0),
   compare_sheet(file.path(out,"markers.tsv.gz"),file.path(ref,"markers.tsv.gz"),"markers"),
   compare_sheet(file.path(out,"marker_sets.tsv"),file.path(ref,"marker_sets.tsv"),"marker_sets"))
old <- read_npz(file.path(retained_allc,"dyads/marker_weights.npz"),c("indices","indptr","data","shape"))
w <- readRDS(file.path(out,"marker_weights.rds"))
stopifnot(all(rev(dim(w)) == old$shape),all(w@p == old$indptr),all(w@i == old$indices),
          length(w@x) == length(old$data),all(w@x == old$data))
cat(length(w@x),"individual dyad weights agree\n")
write_checks(checks,"verification/rna/60ij.tsv")
