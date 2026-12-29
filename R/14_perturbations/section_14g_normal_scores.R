# 14_perturbations/section_14g_normal_scores.R
# Are normally activated genes down relative to normally repressed genes?
# Unit    A log2 difference of gene-set means in one Bap1 library
# Inputs  14e Zhao sets, 15b Sepp transitions, 14f effects, 10d-e counts
# Outputs 14_perturbations/tables/normal_library_scores.tsv and normal_library_models.tsv
# From research/R in cleave run   Rscript 14_perturbations/section_14g_normal_scores.R

suppressPackageStartupMessages(library(dplyr))
source("14_perturbations/library_scores.R")
out <- "14_perturbations/tables"
reference <- "15_cell_identity/tables"
effects <- read.delim(file.path(out,"bap1_three_measurements.tsv.gz"),quote = "",na.strings = c("","NA"))
zhao <- read.delim(file.path(out,"zhao_published_normal_genes.tsv"))
sepp <- read.delim(file.path(reference,"sepp_normal_development.tsv.gz"))
stages <- c("adult","adult_salmon","p12")

# 14g.1  Choose the gene sets entirely from the independent controls
# The Zhao list is selected by the external authors. Sepp contrasts use
# genes with >=1 CPM in each group and a prespecified change magnitude.
sets <- list(zhao_selected_d8_minus_d4 = list(up = zhao$gid[zhao$direction == "gain"],
                                             down = zhao$gid[zhao$direction == "loss"]))
for (name in sort(unique(sepp$contrast),method = "radix")) {
  expressed <- filter(sepp,contrast == name,low_cpm >= 1,high_cpm >= 1)
  for (minimum in c(.585,1)) {
    label <- paste0(name,"_abs",if (minimum == 1) "1.0" else "0.585")
    sets[[label]] <- list(up = expressed$gid[expressed$logFC >= minimum],
                          down = expressed$gid[expressed$logFC <= -minimum])
  }
}

# 14g.2  Give both arms equal weight within matching strata
# A comparison with 20 up genes and 3 down genes has the same weight as one
# with 3 up and 20 down. Each arm contributes its own mean, with weight 3.
# Remove genes marked both up and down before matching.
models <- scores <- list()
for (age in stages) {
  libraries <- rna_libraries(age)
  data <- eligible_rna(effects,age,libraries)
  genes <- data$genes
  log_counts <- data$log_counts
  cells <- lapply(c("unmatched","length","length_baseline"),function(method) score_cells(genes,method))
  names(cells) <- c("unmatched","length","length_baseline")
  for (label in names(sets)) {
    up <- intersect(genes$gid,sets[[label]]$up)
    down <- intersect(genes$gid,sets[[label]]$down)
    ambiguous <- intersect(up,down)
    up <- setdiff(up,ambiguous)
    down <- setdiff(down,ambiguous)
    if (min(length(up),length(down)) < 3L) next
    for (method in names(cells)) {
      comparison <- balance_two_panels(genes,log_counts,up,down,cells[[method]])
      if (is.null(comparison)) stop("No common support for ",age," ",label," ",method)
      weight_up <- if (method == "unmatched") length(up) else comparison$total
      weight_down <- if (method == "unmatched") length(down) else comparison$total
      effect <- library_effect(comparison$score,libraries$metadata)
      header <- data.frame(stage = age,contrast = label,matching = method)
      models[[length(models)+1L]] <- data.frame(
        header,initial_up = length(up),initial_down = length(down),
        used_up = comparison$used_a,used_down = comparison$used_b,weight_up,weight_down,effect)
      scores[[length(scores)+1L]] <- data.frame(
        header,sample = names(comparison$score),score = unname(comparison$score))
    }
  }
}
model_table <- bind_rows(models)
print(filter(model_table,matching == "length_baseline",contrast %in%
               c("P14_defined_vs_diff2_abs0.585","adult_vs_P14_defined_abs0.585","zhao_selected_d8_minus_d4")))
readr::write_tsv(model_table,file.path(out,"normal_library_models.tsv"),num_threads = 1)
readr::write_tsv(bind_rows(scores),file.path(out,"normal_library_scores.tsv"),num_threads = 1)
cat("Saved",nrow(model_table),"comparisons and all sample scores in",out,"\n")
