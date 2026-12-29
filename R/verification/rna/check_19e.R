# From research/R run   Rscript verification/rna/check_19e.R
source("verification/rna/check_table.R")
out <- Sys.getenv("RNA_COMPARE_LONG_DIR","19_long_genes/tables")
replay <- identical(Sys.getenv("RNA_CONTACT_REPLAY"),"yes")
archive <- "../investigations/long_genes/results"
ref <- if (replay) "verification/rna/reference_19_connected" else archive
checks <- list()
for (tag in c("lab100","lab25")) {
  file <- paste0(tag,"_genes.tsv.gz")
  old <- read_check(file.path(ref,file))
  observed <- read_check(file.path(out,file))
  checks[[tag]] <- compare_sheet(observed,old,tag,key = "gid",signed = c("adult_RNA","p12_RNA"),
       exact = c("ncg","map_fraction","measured","full_support","main","changed_parent","expressed"))
  full <- readRDS(file.path(out,paste0(tag,"_genes_unrounded.rds")))
  label <- paste0(tag,"_before_export")
  checks[[label]] <- compare_sheet(full,old,label,key = "gid",atol = 1e-12,rtol = 5.01e-10)
  file <- paste0(tag,"_assays.tsv")
  checks[[file]] <- compare_sheet(file.path(out,file),file.path(archive,file),file,key = "k")
  assays <- readRDS(file.path(out,paste0(tag,"_profiles.rds")))
  for (key in names(assays)) {
    x <- assays[[key]]
    stopifnot(identical(colnames(x$x),rownames(x$design)),all(x$design[,1] == x$mutant),
              identical(unname(x$valid),unname(is.finite(full[[paste0(key,"_diff")]]))))
  }
}
write_checks(do.call(rbind,checks),if (replay) "verification/rna/19e_connected.tsv" else "verification/rna/19e.tsv")
