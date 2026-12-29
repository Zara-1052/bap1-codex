# From research/R run   Rscript verification/rna/check_12f.R
source("verification/rna/check_table.R")
sheets <- c("salmon_isoform_transcript_groups","salmon_isoform_abundance_per_library",
  "salmon_Tet3_ratio_models",as.vector(outer(paste0("salmon_",c("all","p12","p12_original_only")),
    c("_isoform_groups_counts","_isoform_groups_length","_isoform_groups_abundance","_isoform_group_results"),paste0)))
checks <- do.call(rbind,lapply(sheets,function(name) {
  file <- paste0(name, ".tsv")
  compare_sheet(file.path("12_splicing/tables",file),file.path("../investigations/rna/tables",file),
                name,atol = 1e-9,rtol = 1e-10,signed = c("log2FoldChange","log2_ratio_effect"))
}))
write_checks(checks,"verification/rna/12f.tsv")
