# From research/R run   Rscript verification/rna/check_16s.R
source("verification/rna/check_table.R")
out <- "16_external_rna/stages/TRAP_KD"
ref <- "../investigations/perturbation_rna/results"
checks <- list()
for (file in c("core_library_scores.tsv","core_leaveone_library_detail.tsv","core_leaveone_library_summary.tsv",
               list.files(ref,pattern = "^eomes_core_.*[.]tsv$"))) {
  key <- switch(file,core_library_scores.tsv = c("stage","study","panel","sample"),
                core_leaveone_library_detail.tsv = c("stage","panel","omitted_sample"),NULL)
  checks[[file]] <- compare_sheet(file.path(out,file),file.path(ref,file),file,key,
          atol = 1e-9,rtol = 1e-9,hits = c("FDR","QL_FDR","padj"),
          signed = c("complete","pearson","min_leaveout","max_leaveout","logFC","log2FoldChange"))
}
write_checks(do.call(rbind,checks),"verification/rna/16s.tsv")
