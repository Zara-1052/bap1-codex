# From research/R run   Rscript verification/rna/check_19m.R
source("verification/rna/check_table.R")
out <- "19_long_genes/tables"
ref <- "../investigations/long_genes/results"
checks <- list()
for (field in c("genes","support","effects","thinning","calls","omissions")) {
  file <- paste0("component_",field,if (field %in% c("genes","effects")) ".tsv.gz" else ".tsv")
  key <- switch(field,genes = "gid",effects = c("specification","read_cut","control","method","outcome","measure"),
                omissions = c("pairing","removed","unit","kind","measure"),NULL)
  x <- if (endsWith(file,".gz")) readRDS(file.path(out,paste0("component_",field,"_unrounded.rds"))) else
       read_check(file.path(out,file))
  y <- read_check(file.path(ref,file))
  checks[[field]] <- compare_sheet(x,y,file,key,atol = 1e-9,rtol = 1e-9,
      signed = c("value","lo","hi","gap","intron_change","salmon_change","junction_change","exon_change"))
}
write_checks(do.call(rbind,checks),"verification/rna/19m.tsv")
