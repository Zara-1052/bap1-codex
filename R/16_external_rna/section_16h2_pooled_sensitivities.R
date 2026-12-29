# 16_external_rna/section_16h2_pooled_sensitivities.R
# Do pooled signal changes track published RNA responses and Bap1 effects?
# Unit    A gene within a panel, baseline bin or 3'-minus-5' comparison
# Inputs  16h paired effects, 14b verified panels, 14e normal comparisons,
#         14f Bap1 gene estimates for P12 and two adult measurements
# Outputs 16_external_rna/tables/coverage_{published*,intronic*,length*,bap1*,trap*}
# From research/R in cleave run   Rscript 16_external_rna/section_16h2_pooled_sensitivities.R

suppressPackageStartupMessages(library(dplyr))
source("14_perturbations/gene_comparisons.R")
out <- "16_external_rna/tables"
panels <- "14_perturbations/tables"
features <- c("exon_union","intron_only","full_body")
membership <- read.delim(file.path(panels,"published_gene_sets_verified.tsv"),quote = "")
normal <- read.delim(file.path(panels,"zhao_published_normal_genes.tsv"),quote = "")
bap1 <- read.delim(file.path(panels,"bap1_three_measurements.tsv.gz"),quote = "")
labels <- read.delim(file.path(out,"coverage_offsets.tsv"))
read_effects <- function(pair) {
  data.table::fread(file.path(out,paste0("coverage_",pair,".tsv.gz")),nThread = 1,data.table = FALSE)
}
write_results <- function(x,name) {
  path <- file.path(out,paste0("coverage_",name,".tsv"))
  readr::write_tsv(x,path,na = "",num_threads = 1)
  cat(path,nrow(x),"rows\n")
}

# 16h2.1  Restrict to genes with a printed effect
# The principal ratio here uses a pseudocount of one. The reference
# median is already subtracted. Keep the uncentered group mean as a check.
published_agreement <- function(values,panel_name) {
  selected <- filter(membership,panel == panel_name) %>% select(gid,published_effect,direction)
  matched <- inner_join(values,selected,by = c("gene_id_unversioned" = "gid"),relationship = "one-to-one")
  results <- list()
  for (feature in features) for (threshold in 0:1) for (clean in c(FALSE,TRUE)) {
    control <- matched[[paste0("ctrl_",feature)]]
    raw <- matched[[paste0("lfc_",feature,"_pc1")]]
    used <- which(control >= threshold & is.finite(matched$published_effect) & is.finite(raw) &
                  (!clean | !matched$overlap_other_gene))
    if (length(used) < 5L) next
    x <- matched$published_effect[used]
    y <- matched[[paste0("lfc_",feature,"_pc1_median_centered")]][used]
    results[[length(results)+1L]] <- data.frame(feature,min_control_signal = threshold,exclude_overlaps = clean,
      n = length(x),pearson = cor(x,y),spearman = cor(x,y,method = "spearman"),
      sign_agreement = mean(sign(x) == sign(y)),median_abs_difference = median(abs(x-y)),mean_raw_lfc = mean(raw[used]))
  }
  bind_rows(results)
}
etv1 <- read_effects("etv1_vs_ctrl_1")
print(published_agreement(etv1,"etv1"))

# 16h2.2  Ask whether length and starting expression explain the pattern
# Learn deciles across all coding genes above the exon threshold before
# excluding overlapping bodies. Keep at least three genes per cell.
bin_effects <- function(values) {
  coding <- values %>% filter(biotype == "protein_coding",ctrl_exon_union >= 1) %>%
    mutate(length = end-start,length_decile = quantile_band(length)-1L,
           expression_decile = quantile_band(ctrl_exon_union)-1L)
  bind_rows(lapply(c(FALSE,TRUE),function(clean) {
    coding %>% filter(!clean | !overlap_other_gene) %>% group_by(length_decile,expression_decile) %>%
      summarise(exclude_overlaps = clean,n = n(),length_median = median(length),
        exon_baseline_median = median(ctrl_exon_union),
        exon_effect_mean = mean(lfc_exon_union_pc1_median_centered),
        exon_effect_median = median(lfc_exon_union_pc1_median_centered),
        intronic_effect_mean = mean(lfc_intron_only_pc1_median_centered,na.rm = TRUE),.groups = "drop") %>%
      filter(n >= 3L)
  })) %>% arrange(length_decile,expression_decile,exclude_overlaps)
}

# 16h2.3  Does the response weaken toward the 3' end?
# A negative gradient indicates a smaller response in the downstream
# intronic window. Both ends must reach the specified control threshold.
gradient <- function(values,panel_name) {
  selected <- filter(membership,panel == panel_name) %>% select(gid,direction)
  long <- values %>% filter(biotype == "protein_coding",end-start >= 100000L) %>%
    left_join(selected,by = c("gene_id_unversioned" = "gid"),relationship = "one-to-one") %>%
    mutate(direction = coalesce(direction,"other_not_listed"))
  summaries <- list()
  for (threshold in c(.1,1,5)) for (clean in c(FALSE,TRUE)) {
    eligible <- filter(long,ctrl_body5p_intronic >= threshold,ctrl_body3p_intronic >= threshold,
                       !clean | !overlap_other_gene)
    subsets <- c(list(all = eligible),split(eligible,eligible$direction))
    for (group in names(subsets)) for (pc in c("pc0","pc1")) {
      d <- subsets[[group]]
      gradient <- d[[paste0("intronic_gradient_",pc)]]
      ok <- which(is.finite(gradient))
      if (length(ok) < 3L) next
      v <- gradient[ok]
      summaries[[length(summaries)+1L]] <- data.frame(threshold,exclude_overlaps = clean,group,pc,
        n = length(v),mean_gradient = mean(v),median_gradient = median(v),n_negative = sum(v < 0),
        n_positive = sum(v > 0),n_below_neg025 = sum(v <= -.25),n_above_pos025 = sum(v >= .25),
        mean_5p = mean(d[[paste0("lfc_body5p_intronic_",pc,"_median_centered")]][ok]),
        mean_3p = mean(d[[paste0("lfc_body3p_intronic_",pc,"_median_centered")]][ok]))
    }
  }
  bind_rows(summaries)
}

# 16h2.4  Hold Bap1 baseline at >= 10 and vary the external threshold
# Adult TE and adult Salmon measure the same animals. Keep the two estimates
# separate. The exon threshold applies even to comparisons with intronic RNA.
bap1_agreement <- function(values) {
  rows <- list()
  for (age in c("adult","adult_salmon","p12")) {
    b <- filter(bap1,stage == age,baseline >= 10,is.finite(bap1),biotype == "protein_coding") %>%
      select(gid,bap1)
    data <- inner_join(b,values,by = c("gid" = "gene_id_unversioned"),relationship = "one-to-one")
    for (feature in features) for (threshold in c(1,5)) for (clean in c(FALSE,TRUE)) {
      effect <- data[[paste0("lfc_",feature,"_pc1_median_centered")]]
      i <- which(data$ctrl_exon_union >= threshold & is.finite(effect) & (!clean | !data$overlap_other_gene))
      if (length(i) < 5L) next
      rows[[length(rows)+1L]] <- data.frame(stage = age,feature,threshold,exclude_overlaps = clean,
        n = length(i),pearson = cor(effect[i],data$bap1[i]),spearman = cor(effect[i],data$bap1[i],method = "spearman"))
    }
  }
  bind_rows(rows)
}
agreement <- gradients <- bins <- correlations <- list()
fans <- filter(labels,grepl("_vs_ctrl_",pair))
for (i in seq_len(nrow(fans))) {
  name <- fans$pair[i]
  kd <- fans$kd[i]
  values <- read_effects(name)
  if (kd != "slc8a1") agreement[[name]] <- published_agreement(values,kd)
  gradients[[name]] <- gradient(values,kd)
  bins[[name]] <- bin_effects(values)
  correlations[[name]] <- bap1_agreement(values)
  cat(name,nrow(gradients[[name]]),"gradient summaries\n")
}
write_results(bind_rows(agreement,.id = "pair"),"published_concordance")
write_results(bind_rows(gradients,.id = "pair"),"intronic_gradients")
write_results(bind_rows(bins,.id = "pair"),"length_expression_bins")
write_results(bind_rows(correlations,.id = "pair"),"bap1_correlations")

# 16h2.5  TRAP enriches ribosome-associated RNA
# Test exons and whole bodies separately in normal day 8 versus day 4.
# A gene in both published normal panels contributes a row to each.
brd4 <- read_effects("brd4_vs_trap_ctrl")
write_results(published_agreement(brd4,"brd4"),"trap_brd4_published_agreement")
development <- read_effects("trap_normal_d8_vs_d4") %>%
  inner_join(normal,by = c("gene_id_unversioned" = "gid"),relationship = "one-to-many")
agreement <- bind_rows(lapply(c("exon_union","full_body"),function(measure) {
  control <- development[[paste0("ctrl_",measure)]]
  eligible <- which(control >= 1 & is.finite(development$published_effect))
  x <- development$published_effect[eligible]
  y <- development[[paste0("lfc_",measure,"_pc1_median_centered")]][eligible]
  data.frame(measure,n = length(x),pearson = cor(x,y),spearman = cor(x,y,method = "spearman"),
             sign_agreement = mean(sign(x) == sign(y)))
}))
print(agreement)
write_results(agreement,"trap_normal_published_agreement")
