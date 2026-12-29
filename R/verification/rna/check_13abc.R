# From research/R run   Rscript verification/rna/check_13abc.R
source("verification/rna/check_table.R")
sheets <- c("cell_marker_gene_counts","cell_marker_scores_per_sample","cell_marker_panel_sensitivity",
            "candidate_cell_marker_sensitivity","xu_reference_marker_signatures","xu_reference_signature_effects",
            "xu_reference_signature_scores","xu_reference_marker_eligibility","xu_reference_sample_metadata",
            "xu_reference_candidate_context","followup_ubc_regional_gene_effects","within_mutant_marker_deletion_ratio")
checks <- do.call(rbind,lapply(sheets,function(name) {
  file <- paste0(name,".tsv")
  compare_sheet(file.path("13_cell_state/tables",file),file.path("../investigations/rna/tables",file),
                name,exact = c("n_markers","source","genes","si_rank"),signed = c("log2_effect","log2FoldChange"),
                hits = c("padj","padj_panels","padj_classes"))
}))
write_checks(checks,"verification/rna/13abc.tsv")
