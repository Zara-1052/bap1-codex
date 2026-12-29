# From research/R run   Rscript verification/rna/check_19g.R
source("verification/rna/check_table.R")
source("19_long_genes/regions.R")
out <- Sys.getenv("RNA_COMPARE_LONG_DIR","19_long_genes/tables")
replay <- identical(Sys.getenv("RNA_CONTACT_REPLAY"),"yes")
archive <- "../investigations/long_genes/results"
ref <- if (replay) "verification/rna/reference_19_connected" else archive
checks <- list()
for (tag in c("lab100","lab25")) for (field in c("rotation_samples","rotation_results","rotation_summary",
                                        "rotation_support","rotation_weights","joint_measurements","joint_weights")) {
  name <- paste(tag,field,sep = "_")
  x <- readRDS(file.path(out,paste0(name,"_unrounded.rds")))
  y <- read_long(file.path(ref,paste0(name,if (nrow(x) > 100L) ".tsv.gz" else ".tsv")))
  if (field == "joint_measurements") x$balanced[x$balanced == ""] <- NA_character_
  signed <- if (endsWith(field,"weights")) names(x)[-(1:2)] else c("effect","lo","hi","chr_lo","chr_hi")
  checks[[name]] <- compare_sheet(x,y,name,atol = 1e-9,rtol = 1e-9,signed = signed)
}
write_checks(do.call(rbind,checks),if (replay) "verification/rna/19g_connected.tsv" else "verification/rna/19g.tsv")
