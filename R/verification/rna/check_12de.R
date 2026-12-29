# From research/R run   Rscript verification/rna/check_12de.R
source("verification/rna/check_table.R")
sheets <- c("adult_targeted_gene_body_counts","adult_targeted_gene_body_effects",
            "tet_isoform_sensitivity","dnmt3a_junction_sensitivity")
checks <- do.call(rbind,lapply(sheets,function(name) {
  file <- paste0(name,".tsv")
  compare_sheet(file.path("12_splicing/tables",file),file.path("../investigations/rna/tables",file),
                name,exact = c("start","end"),signed = c("log2_effect","log2FoldChange"))
}))
write_checks(checks,"verification/rna/12de.tsv")
