# From research/R in mariner_env run   Rscript verification/rna/check_60l.R
suppressPackageStartupMessages(library(Matrix))
source("verification/rna/check_table.R")
source("60_composition/atlas.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
records <- list()
for (tag in c("all12","six","six_half0","six_half1","nine")) {
  old <- read_npz(file.path(retained_allc,"dyads",paste0(tag,".npz")),c("indices","indptr","data","shape"))
  w <- readRDS(file.path("60_composition/shared",paste0(tag,".rds")))$weights
  stopifnot(all(rev(dim(w)) == old$shape),all(w@p == old$indptr),all(w@i == old$indices),
            length(w@x) == length(old$data),all(w@x == old$data))
  records[[tag]] <- data.frame(support = tag,n = length(w@x),errors = sum(w@x != old$data))
}
readr::write_tsv(do.call(rbind,records),"verification/rna/60l_weights.tsv",num_threads = 1)
checks <- lapply(c("shared_dyad_references.tsv","shared_dyad_lab_sum.tsv","shared_dyad_lab_mod.tsv"),function(file) {
  compare_sheet(file.path(out,file),file.path(ref,file),file,signed = c("delta","lo","hi"))
})
checks$support <- compare_sheet(file.path(out,"composition_support.tsv"),
   "../investigations/counts/results/composition_support.tsv","composition_support")
write_checks(do.call(rbind,checks),"verification/rna/60l.tsv")
