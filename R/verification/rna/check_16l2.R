# From research/R run   Rscript verification/rna/check_16l2.R
source("verification/rna/check_table.R")
checks <- list()
for (stage in c("fans_provisional","fans_confirmed","TRAP_KD")) {
  for (type in c("library_counts","contrasts")) {
    path <- file.path("stages",stage,paste0("public_candidate_",type,".tsv"))
    key <- c("gene_id","measure",if (type == "library_counts") "run_accession" else "contrast")
    x <- read_check(file.path("16_external_rna",path))
    y <- read_check(file.path("../investigations/perturbation_rna/results",path))
    checks[[path]] <- compare_sheet(x,y,path,key,atol = 1e-9,rtol = 1e-10,
                                    signed = c("logFC","QL_logFC"),hits = c("FDR","QL_FDR"))
    if (type == "contrasts") {
      for (field in c("FDR","QL_FDR")) {
        id <- function(z) do.call(paste,c(z[key],sep = "/"))
        stopifnot(setequal(id(x)[as.numeric(x[[field]]) < .01],id(y)[as.numeric(y[[field]]) < .01]))
      }
    }
  }
}
write_checks(do.call(rbind,checks),"verification/rna/16l2.tsv")
