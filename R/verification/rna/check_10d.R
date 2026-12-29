# From research/R run   Rscript verification/rna/check_10d.R
source("verification/rna/check_table.R")
out <- "10_rna/tables"
reference <- "../investigations/rna/tables"
# Check the full Cartesian set of stage-specific outputs, including every
# early partial run, the adjusted adult branch and joint interactions.
imports <- c("p12", "all", "p12_no_largest", "p12_original_only")
cohorts <- c("p12", "p12_all_import", "adult", "p12_no_largest", "p12_original_only")
expand_names <- function(...) do.call(paste, c(unname(as.list(expand.grid(..., stringsAsFactors = FALSE))), sep = "_"))
sheets <- c(expand_names(imports, c("estimated_gene_fragments","gene_tpm","gene_effective_lengths")),
            expand_names(cohorts, c("adjusted","unadjusted"), c("genes","normalized_counts")),
            expand_names("joint", c("adjusted","unadjusted"),
                         c("adult_genotype","early_genotype","genotype_age_interaction")),
            "joint_adjusted_common_genotype", "joint_unadjusted_ctrl_adult_vs_early",
            "joint_unadjusted_normalized_counts")
checks <- do.call(rbind, lapply(sheets, function(name) {
  file <- paste0("salmon_",name,".tsv")
  cat(file, "\n")
  compare_sheet(file.path(out, file), file.path(reference, file), file, key = "gene_id",
                exact = c("start","end","gene_in_transcript_index","in_model"),
                atol = 1e-9, rtol = 1e-10)
}))
write_checks(checks, "verification/rna/10d.tsv")
