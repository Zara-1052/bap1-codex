# From research/R in mariner_env run   Rscript verification/rna/check_19hi.R
source("verification/rna/check_table.R")
source("19_long_genes/regions.R")
out <- Sys.getenv("RNA_COMPARE_LONG_DIR","19_long_genes/tables")
replay <- identical(Sys.getenv("RNA_CONTACT_REPLAY"),"yes")
archive <- "../investigations/long_genes/results"
ref <- if (replay) "verification/rna/reference_19_connected" else archive
checks <- list()
for (field in c("support","common","rotations","influence","summary")) {
  label <- paste0("resolution_",field)
  file <- paste0(label,if (field == "summary") ".tsv" else ".tsv.gz")
  checks[[label]] <- compare_sheet(read_long(file.path(out,file)),read_long(file.path(ref,file)),label,
          atol = 1e-9,rtol = 1e-9,signed = c("weight","estimate","lo","hi","effect","low","high"))
}
for (field in c("coverage","effects","libraries","rotations","summary")) {
  label <- paste0("neighbor_",field)
  file <- paste0(label,".tsv.gz")
  x <- readRDS(file.path(out,paste0(label,"_unrounded.rds")))
  y <- read_long(file.path(ref,file))
  checks[[label]] <- compare_sheet(x,y,label,atol = 1e-9,rtol = 1e-9,
                                  signed = c("estimate","lo","hi","effect","summary","value"))
}
write_checks(do.call(rbind,checks),if (replay) "verification/rna/19hi_connected.tsv" else "verification/rna/19hi.tsv")
