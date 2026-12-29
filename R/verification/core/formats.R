# Rscript verification/core/formats.R from research/R
source("shared/formats.R")
retained <- "/data2/codex/work/retained"
x <- read_npz(file.path(retained, "cg/chr19.npz"))
str(x)
stopifnot(nrow(x$rates) == length(x$pos), dim(x$rates)[2L] == length(x$sample_id))
s <- read_h5(file.path(retained, "signal/P12_ac_ctrl_230815_1.h5"), "chr1")
p <- read_parquet(file.path(retained, "regions/genes_body.parquet"), c("chrom", "start", "end"))
str(p)
track <- read.delim("../manifests/chromatin_tracks.tsv")$path[1]
r <- read_bigwig(track, "chr1", 0L, 4000000L)
print(head(r))
stopifnot(identical(r$value, s[r$start %/% 50 + 1]), nrow(p) > 0, p$start[1] == 3205900)
print(sessionInfo())
