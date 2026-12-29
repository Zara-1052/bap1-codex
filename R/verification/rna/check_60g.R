# From research/R in mariner_env run   Rscript verification/rna/check_60g.R
suppressPackageStartupMessages(library(Matrix))
source("verification/rna/check_table.R")
source("60_composition/atlas.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
old <- read_npz(file.path(retained_allc,"dyads/weights.npz"),c("indices","indptr","data","shape"))
w <- readRDS(file.path(out,"weights_sum.rds"))
stopifnot(all(rev(dim(w)) == old$shape),all(w@p == old$indptr),all(w@i == old$indices),
          length(w@x) == length(old$data))
print(c(entries = length(w@x),maximum_mass_change = max(abs(w@x-old$data))))
stopifnot(all(w@x == old$data))
checks <- lapply(c("target_sets.tsv","target_sets_mod.tsv"),function(file) {
  compare_sheet(file.path(out,file),file.path(ref,file),file)
})
write_checks(do.call(rbind,checks),"verification/rna/60g.tsv")
