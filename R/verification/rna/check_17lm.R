# From research/R run   Rscript verification/rna/check_17lm.R
source("verification/rna/check_table.R")
ref <- "../investigations/perturbation_rna/results/stages/fans_provisional"
out <- "16_external_rna/stages/fans_provisional"
checks <- list()
for (file in list.files(ref,pattern = "^provisional_(exact|etv1).*tsv")) {
  cat(file,"\n")
  x <- data.table::fread(file.path(out,file),data.table = FALSE,nThread = 1)
  y <- data.table::fread(file.path(ref,file),data.table = FALSE,nThread = 1)
  checks[[file]] <- compare_sheet(x,y,file,atol = 1e-9,rtol = 1e-9,hits = c("pvalue","q"),
                     signed = c("pearson","lo","hi","mut_minus_ctrl","effect","ci_low","ci_high"))
}
write_checks(do.call(rbind,checks),"verification/rna/17lm.tsv")
