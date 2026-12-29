# From research/R run   Rscript verification/rna/check_11ab.R
source("verification/rna/check_table.R")
releases <- c("adult","p12_tads","p12_early_modality","young_vs_adult_ctrl")
sheets <- c("gencode_vM10_gene_annotation",paste0(releases, "_genes"),
            "workbook_audit","workbook_candidates","workbook_candidate_sample_counts",
            "p12_shared_library_audit","p12_workbook_gene_comparison",
            paste0(releases,"_inferred_integer_counts"),"workbook_inferred_size_factors",
            "workbook_inferred_integer_overlap","workbook_mixed_label_audit",
            "workbook_gene_label_annotation","workbook_gene_label_annotation_updated_symbols",
            "workbook_updated_mapping_audit","adult_workbook_release_coverage",
            "adult_workbook_high_expression_missing_genes")
checks <- do.call(rbind, lapply(sheets, function(name) {
  file <- paste0(name, ".tsv")
  key <- if (name == "workbook_updated_mapping_audit") c("source","mapping_method") else NULL
  if (name == "adult_workbook_high_expression_missing_genes") {
    # Scarna10 and Gm28967 share an identical baseMean. Check the complete
    # descending series and the two tied IDs before aligning rows by gene ID.
    current <- read_check(file.path("11_workbooks/tables",file))
    previous <- read_check(file.path("../investigations/rna/tables",file))
    changed <- current$gene_id != previous$gene_id
    print(current[changed, ])
    print(previous[changed, ])
    stopifnot(all(as.numeric(current$baseMean) == as.numeric(previous$baseMean)))
    key <- "gene_id"
  }
  compare_sheet(file.path("11_workbooks/tables",file), file.path("../investigations/rna/tables",file),
                name, key = key, exact = c("vM10_start","vM10_end"))
}))
write_checks(checks, "verification/rna/11ab.tsv")
