# From research/R run   Rscript verification/rna/check_18a.R
source("verification/rna/check_table.R")
previous <- "verification/rna/iterations/18a_supplied"
out <- "18_local_rna/tables"
x <- readRDS(file.path(out,"windows.rds"))
y <- readRDS(file.path(previous,"windows.rds"))
stopifnot(identical(names(x),names(y)),nrow(x) == 131550L,ncol(x) == 127L)
sha <- function(root) digest::digest(file = file.path(root,"tile_sites.tsv"),algo = "sha256")
stopifnot(sha(previous) == sha(out),sha(out) == sha("/data2/codex/work/retained/local_rna/tiles"))
cat("The ordered site file used for 17b matches both supplied and regenerated inputs\n")
write_checks(compare_sheet(x,y,"compact_windows",atol = 0,rtol = 0),"verification/rna/18a.tsv")
