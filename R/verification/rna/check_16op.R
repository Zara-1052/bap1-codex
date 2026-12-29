# From research/R in cleave run   Rscript verification/rna/check_16op.R
source("verification/rna/check_table.R")
out <- "16_external_rna/stages"
ref <- "../investigations/perturbation_rna/results/stages"
checks <- list()
fields <- c("joint_gene_effects.tsv.gz","partial_correlations.tsv","regression_coefficients.tsv",
            "heldout_prediction.tsv","residual_weights.tsv.gz","bap1_library_signatures.tsv",
            "external_library_signatures.tsv","external_direct_signatures.tsv","split_reliability.tsv")
for (stage in c("fans_confirmed","TRAP_KD")) for (measure in c("exon","body","introns")) {
  current <- if (stage == "TRAP_KD" && measure == "exon") stage else "fans_confirmed"
  for (field in fields) {
    file <- paste0("full_",measure,"_",field)
    key <- if (grepl("tsv.gz",field,fixed = TRUE)) c("stage","gid") else NULL
    name <- paste(stage,file)
    checks[[name]] <- compare_sheet(file.path(out,current,file),file.path(ref,stage,file),name,key,
      atol = 1e-9,rtol = 1e-9,hits = c("pvalue","q"),
      signed = c("pearson_first","pearson_second","difference","beta","ci_low","ci_high","mut_minus_ctrl",
                 "effect","heldout_r2","split_pearson","split_spearman","etv1","brd4","top1_2b","bap1"))
  }
}
write_checks(do.call(rbind,checks),"verification/rna/16op.tsv")
