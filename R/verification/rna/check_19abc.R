# From research/R in mariner_env run   Rscript verification/rna/check_19abc.R
source("verification/rna/check_table.R")
ref <- "../investigations/long_genes/results"
out <- "19_long_genes/tables"
checks <- list()
for (name in c("genes","gene_identity","intervals","pc1","external_signal","tile_checks")) {
  file <- paste0(name,if (name == "tile_checks") ".tsv" else ".tsv.gz")
  old <- read_check(file.path(ref,file))
  observed <- read_check(file.path(out,file))
  checks[[name]] <- compare_sheet(observed,old,name,exact = c("nref","ncg","valid_bp","covered_bp","center",
                  "tss","length","common","start","end"),signed = c("adult_RNA","p12_RNA","interaction_RNA"))
  if (name %in% c("intervals","pc1","external_signal")) {
    x <- readRDS(file.path(out,paste0(name,"_unrounded.rds")))
    checks[[paste0(name,"_raw")]] <- compare_sheet(x,old,paste0(name,"_raw"),rtol = 5.01e-10,atol = 1e-12)
  }
}
write_checks(do.call(rbind,checks),"verification/rna/19abc.tsv")
