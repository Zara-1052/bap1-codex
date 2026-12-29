# From research/R run   Rscript verification/rna/check_13d.R
source("verification/rna/check_table.R")
out <- "13_cell_state/tables"
reference <- "../investigations/rna/tables"
sheets <- as.vector(outer(c("crossfit","gene_effects","block_bootstrap"),c("","_updated_symbols"),paste0))
checks <- do.call(rbind,lapply(sheets,function(label) {
  file <- paste0("rna_developmental_alignment_",label,".tsv")
  cat(file,"\n")
  compare_sheet(file.path(out,file),file.path(reference,file),label,
                exact = c("n_genes","replicate","n_blocks","vM10_start","vM10_end","start","end"),
                signed = c("pearson","spearman","mean_crossfit_pearson","mean_crossfit_slope"))
}))
write_checks(checks,"verification/rna/13d.tsv")
