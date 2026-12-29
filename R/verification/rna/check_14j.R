# From research/R run   Rscript verification/rna/check_14j.R
plot_root <- "14_perturbations/tables"
source_root <- "../investigations/perturbation_rna/results"
tab <- function(label) readr::read_tsv(file.path(plot_root,paste0("plot_",label,".tsv")),
                                      show_col_types = FALSE,num_threads = 1)
reference <- function(file) read.delim(file.path(source_root,file),quote = "",na.strings = c("","NA"))
compare_terms <- function(selected,source,fields) {
  ix <- match(paste(selected$stage,selected$contrast),paste(source$stage,source$contrast))
  stopifnot(!anyNA(ix),!anyDuplicated(ix))
  for (field in fields) stopifnot(max(abs(selected[[field]] - source[[field]][ix])) < 1e-9)
}
effects <- reference("bap1_effects.tsv.gz")
for (version in c("verified","historical")) {
  suffix <- if (version == "verified") "_verified" else ""
  models <- reference(paste0("specificity_adjusted_library_models",suffix,".tsv"))
  selected <- tab(paste0("matched_",version))
  stopifnot(nrow(selected) == 15L)
  compare_terms(selected,subset(models,matching == "plus_normal_specificity"),c("mut_minus_ctrl","ci_low","ci_high"))
  genes <- reference(paste0("published_gene_sets",suffix,".tsv"))
  points <- tab(paste0("effects_",version))
  medians <- tab(paste0("medians_",version))
  curves <- tab(paste0("kernels_",version))
  panels <- c("etv1","etv1","brd4","brd4","top1_2b","top1_2b","etv1_loss","brd4_loss")
  sides <- c("loss","gain","loss","gain","loss","gain","loss","loss")
  for (age in c("adult","p12")) for (i in 1:8) {
    chosen <- genes$gid[genes$panel == panels[i] & genes$direction == sides[i]]
    group <- subset(effects, stage == age & gid %in% chosen & chrom %in% paste0("chr",1:19) &
                    baseline >= 10 & is.finite(bap1))
    observed <- subset(points,stage == age & panel == panels[i] & direction == sides[i])
    stopifnot(setequal(observed$gid,group$gid),nrow(group) == nrow(observed),
              max(abs(observed$bap1 - group$bap1[match(observed$gid,group$gid)])) < 1e-12)
    summary <- subset(medians,stage == age & order == i)
    stopifnot(summary$n == nrow(group),abs(summary$median-median(group$bap1)) < 1e-12)
    curve <- subset(curves,stage == age & order == i)
    grid <- seq(min(group$bap1),max(group$bap1),length.out = 100L)
    h <- sd(group$bap1)/nrow(group)^.2
    shape <- rowSums(exp(-.5*(outer(grid,group$bap1,"-")/h)^2))
    stopifnot(max(abs(curve$value - c(grid,rev(grid)))) < 1e-12,
              max(abs(curve$position[1:100] - (i-.39*shape/max(shape)))) < 1e-12)
  }
  cat(version,nrow(points),"gene estimates and",nrow(curves),"density coordinates checked\n")
}
normal <- subset(reference("sepp_bap1_correlations.tsv"),min_bap1_ctrl == 10 & min_cpm_both == 1)
scores <- subset(reference("normal_library_models.tsv"),matching == "length_baseline")
compare_terms(tab("normal_correlations"),transform(normal,ci_low = pearson_low, ci_high = pearson_high),
              c("pearson","ci_low","ci_high"))
compare_terms(tab("normal_scores"),scores,c("mut_minus_ctrl","ci_low","ci_high"))
cat("Verified the stage-specific matched contrasts and normal RNA alignment figures\n")
