# From research/R run   Rscript verification/rna/check_16t.R
source("verification/rna/check_table.R")
out <- "16_external_rna/tables"
ref <- "../investigations/perturbation_rna/results"
checks <- list()
for (name in c("common_fans_effects.tsv.gz","gradient_direct.tsv","bap1_direct_comparison.tsv","common_length_bins.tsv",
               "length_matched_contrasts.tsv","length_matched_bap1_library_models.tsv","gradient_bap1_expression_models.tsv")) {
  file <- paste0("coverage_",name)
  x <- data.table::fread(file.path(out,file),nThread = 1,data.table = FALSE)
  y <- data.table::fread(file.path(ref,file),nThread = 1,data.table = FALSE)
  if (name == "bap1_direct_comparison.tsv") {
    historical <- read.delim(file.path(out,"coverage_bap1_direct_comparison_historical.tsv"))
    checks[["historical"]] <- compare_sheet(historical,y,"historical")
    missing <- y$measure == "exon_union" & y$model == "partial_normal_and_specificity"
    stopifnot(sum(missing) == 3L,all(is.na(x$control_diff_pearson) == missing),
              all(is.na(x$control_diff_spearman) == missing))
    y$control_diff_pearson[missing] <- NA_real_
    y$control_diff_spearman[missing] <- NA_real_
  }
  key <- switch(name,common_fans_effects.tsv.gz = "gid",
                common_length_bins.tsv = c("stage","baseline_bin","etv1_bin","top_bin","span_group"),NULL)
  checks[[name]] <- compare_sheet(x,y,name,key,atol = 1e-9,rtol = 1e-9,hits = "pvalue",
    signed = c("beta","ci_low","ci_high","difference","etv1_minus_top_mean","bap1","mut_minus_ctrl"))
}
write_checks(do.call(rbind,checks),"verification/rna/16t.tsv")
