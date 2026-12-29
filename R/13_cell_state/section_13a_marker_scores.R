# 13_cell_state/section_13a_marker_scores.R
# Does the Bap1 response resemble a change in cell identity or maturation?
# Unit    One equal-weight marker score in one library
# Inputs  Historical fixed panel, 10d-e counts and 11a,c,d workbook metadata
# Outputs 13_cell_state/tables/cell_marker_* and candidate_cell_marker_sensitivity.tsv
# From research/R in mariner_env run   Rscript 13_cell_state/section_13a_marker_scores.R

source("13_cell_state/marker_counts.R")
rna <- "10_rna/tables"
workbooks <- "11_workbooks/tables"
out <- "13_cell_state/tables"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
markers <- read.delim("../investigations/rna/tables/cell_marker_panels.tsv", quote = "")
sources <- c("adult","adult_te","p12_tads","p12_early_modality",
             "salmon_p12_original_only","salmon_p12","salmon_adult")
targets <- c("Bap1","Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Mecp2",
             "Slc23a1","Slc23a2","Slc2a1","Slc2a3")
non_target <- c("purkinje","astrocyte","oligodendrocyte","opc","microglia","vascular","inhibitory")
write_tsv <- function(x,label) {
  write.table(x,file.path(out,paste0(label,".tsv")),sep = "\t",quote = FALSE,row.names = FALSE)
  cat(sprintf("%s   %d rows\n",label,nrow(x)))
}

# 13a.1  Follow the four mature granule markers in early nuclear RNA
# Center each log2(count + 1) row across all ten animals. This gives genes
# with different abundance equal weight in the score rather than pooling RNA.
early <- marker_libraries("salmon_p12",rna,workbooks)
genes <- markers$gene_symbol[markers$panel == "granule_mature"]
mature <- marker_panel(early$counts,genes)
print(mature$counts)
print(mature$eligible)
print(round(mature$centered,3))
animals <- early$metadata
animals$score <- mature$score
print(animals[c("public_name","age","sex","condition","score")])
print(marker_effect(lm(score ~ age + sex + condition,animals)))

# 13a.2  Build each source's panel from the same detection criterion
# Save each excluded marker and its observed or missing count. A workbook
# omission cannot be interpreted as a biological zero.
all_counts <- all_scores <- all_models <- candidate_models <- list()
for (source_name in sources) {
  source_data <- marker_libraries(source_name,rna,workbooks)
  counts <- source_data$counts
  samples <- source_data$metadata
  labels <- colnames(counts)
  adult <- "stratum" %in% names(samples)
  has_age <- "age_days" %in% names(samples)
  adjusted <- if (adult) y ~ stratum + condition else if (has_age) y ~ age + sex + condition else y ~ sex + condition
  adjusted_label <- switch(source_name,p12_tads = "sex_age_provisional_match",
                           p12_early_modality = "sex_adjusted", "metadata_adjusted")
  scores <- list()
  for (panel in unique(markers$panel)) {
    genes <- markers$gene_symbol[markers$panel == panel]
    value <- marker_panel(counts,genes)
    for (i in seq_along(genes)) {
      all_counts[[length(all_counts)+1L]] <- data.frame(
        source = source_name,panel,gene_symbol = genes[i],sample = labels,condition = samples$condition,
        normalized_count = value$counts[i, ],used_in_score = value$eligible[i])
    }
    if (!any(value$eligible)) next
    scores[[panel]] <- data.frame(panel, sample = labels, score = value$score,
                                  n_markers = length(value$used),genes = paste(value$used,collapse = ","))
  }

  # 13a.3  A broad relative marker score weights classes equally
  # Require two detectable genes in each contributing comparison class and
  # at least four classes overall. The two granule references stay separate.
  available <- intersect(non_target,names(scores))
  available <- available[vapply(scores[available],function(x) x$n_markers[1] >= 2,logical(1))]
  if (length(available) >= 4L) {
    comparison <- rowMeans(do.call(cbind,lapply(scores[available],function(x) x$score)))
    n_reference <- sum(vapply(scores[available],function(x) x$n_markers[1],numeric(1)))
    scores$non_target_broad <- data.frame(panel = "non_target_broad", sample = labels,
      score = comparison,n_markers = n_reference,genes = paste(available,collapse = ","))
    for (reference in intersect(c("granule_lineage","granule_mature"),names(scores))) {
      label <- paste0("non_target_minus_",reference)
      scores[[label]] <- data.frame(panel = label,sample = labels,score = comparison - scores[[reference]]$score,
        n_markers = n_reference + scores[[reference]]$n_markers[1],genes = paste("non_target_broad minus",reference))
    }
  }
  values <- do.call(rbind,scores)
  values$source <- source_name
  values$condition <- samples$condition[match(values$sample,labels)]
  values$public_name <- if (has_age) samples$public_name[match(values$sample,labels)] else NA
  all_scores[[source_name]] <- values

  # 13a.4  Model animal-level scores and vary the adjustment
  # Omissions are for the unadjusted fit. Correct over the tested panels
  # separately for each source and model, including the derived scores.
  effects <- list()
  for (label in names(scores)) {
    samples$y <- scores[[label]]$score
    raw <- marker_effect(lm(y ~ condition,samples))
    omitted <- vapply(seq_len(nrow(samples)),function(i) {
      coef(lm(y ~ condition,samples[-i, ]))["conditionmut"]
    },numeric(1))
    baseline <- marker_effect(lm(adjusted,samples))
    effects[[label]] <- data.frame(source = source_name,panel_or_gene = label,
      model = c("unadjusted",adjusted_label),rbind(raw,baseline),
      loo_min = c(min(omitted),NA),loo_max = c(max(omitted),NA),
      n_markers = scores[[label]]$n_markers[1],genes = scores[[label]]$genes[1])
  }
  fitted <- do.call(rbind,effects)
  fitted$padj_panels <- ave(fitted$pvalue,fitted$model,FUN = function(x) p.adjust(x,"BH"))
  all_models[[source_name]] <- fitted
  print(subset(fitted,panel_or_gene %in% c("granule_mature","cycling","ubc") & model == adjusted_label,
               select = c(source,panel_or_gene,log2_effect,padj_panels,n_markers)))

  # 13a.5  Condition on a marker score only as an exploratory sensitivity
  # This covariate can itself be affected by genotype. A changed coefficient
  # cannot distinguish differences in cell abundance from altered cell state.
  if ("non_target_minus_granule_lineage" %in% names(scores)) {
    samples$proxy <- scores$non_target_minus_granule_lineage$score
    for (gene in intersect(targets,rownames(counts))) {
      x <- counts[gene, ]
      if (any(!is.finite(x)) || mean(x) < 1) next
      samples$y <- log2(x + 1)
      original <- marker_effect(lm(adjusted,samples))
      conditioned <- marker_effect(lm(update(adjusted,. ~ . + proxy),samples))
      candidate_models[[length(candidate_models)+1L]] <- data.frame(source = source_name,panel_or_gene = gene,
        model = c("metadata_baseline","plus_cell_marker_score"),rbind(original,conditioned))
    }
  }
}
write_tsv(do.call(rbind,all_counts),"cell_marker_gene_counts")
write_tsv(do.call(rbind,all_scores),"cell_marker_scores_per_sample")
write_tsv(do.call(rbind,all_models),"cell_marker_panel_sensitivity")
write_tsv(do.call(rbind,candidate_models),"candidate_cell_marker_sensitivity")
