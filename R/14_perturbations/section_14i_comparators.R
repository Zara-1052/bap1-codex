# 14_perturbations/section_14i_comparators.R
# Are the Bap1 overlaps specific to Brd4 and Etv1, or also seen with Zic loss?
# Unit    Mapped gene in the cultured Zic study and per-library Bap1 score
# Inputs  Minto supplement 5, 10a annotation, 14b,f,h tables, 15b normal fits
# Outputs 14_perturbations/tables/minto_zic_* and literature_candidate_effects.tsv
# From research/R in cleave run   Rscript 14_perturbations/section_14i_comparators.R

suppressPackageStartupMessages({library(readxl);library(dplyr)})
source("14_perturbations/state_adjustment.R")
book <- "/data2/codex/work/downloads/literature/12915_2024_1989_MOESM5_ESM.xlsx"
out <- "14_perturbations/tables"
stages <- c("adult","adult_salmon","p12")
write_tsv <- function(x,file) {
  readr::write_tsv(x,file.path(out,file),num_threads = 1,na = "")
  cat(file,nrow(x),"rows\n")
}
read_tsv <- function(name) read.delim(file.path(out,name),na.strings = c("NA",""),quote = "")
effects <- read_tsv("bap1_three_measurements.tsv.gz")
complete <- read_tsv("specificity_complete_genes.tsv.gz")
verified <- read_tsv("published_gene_sets_verified.tsv")

# 14i.1  Recover the original literature candidate comparison
# Keep the exact evidence labels beside the fixed list. A missing published
# effect can mean the transcript was absent from the selected RNA table.
candidates <- read.delim("14_perturbations/literature_panel.tsv",quote = "")
transitions <- read.delim("15_cell_identity/tables/sepp_normal_development.tsv.gz")
panel_effects <- verified %>% select(gid,panel,published_effect) %>%
  tidyr::pivot_wider(names_from = panel,values_from = published_effect,names_sort = TRUE)
normal_effects <- transitions %>% select(gid,contrast,logFC) %>%
  tidyr::pivot_wider(names_from = contrast,values_from = logFC,names_sort = TRUE)
candidate_table <- effects %>% inner_join(candidates,by = "symbol",relationship = "many-to-one") %>%
  left_join(panel_effects,by = "gid",relationship = "many-to-one") %>%
  left_join(normal_effects,by = "gid",relationship = "many-to-one")
print(filter(candidate_table,symbol %in% c("Etv1","Grin2c","Gabra6")) %>%
        select(stage,symbol,bap1,etv1,brd4,P14_defined_vs_diff2))
write_tsv(candidate_table,"literature_candidate_effects.tsv")

# 14i.2  Map the published Zic estimates by unambiguous symbol
# The comparator uses cultured granule neurons. It addresses generality,
# without declaring that the cell state matches either lab cohort.
raw <- read_xlsx(book,sheet = "in-vitro Zic-Gene Results",guess_max = 50000,
                 trim_ws = FALSE,.name_repair = "unique_quiet")
names(raw) <- trimws(names(raw))
names(raw)[names(raw) == "Gene Symbol"] <- "symbol"
stopifnot(!anyDuplicated(raw$symbol))
annotation <- read.delim("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv")
symbols <- annotation %>% filter(!duplicated(gene_symbol),!duplicated(gene_symbol,fromLast = TRUE)) %>%
  transmute(symbol = gene_symbol,gid = gene_id_unversioned)
mapped <- left_join(raw,symbols,by = "symbol",relationship = "one-to-one")
unmapped <- filter(mapped,is.na(gid))
write_tsv(mapped,"minto_zic_gene_mapping.tsv.gz")
lists <- list()
for (zic in c("Zic1","Zic2")) {
  effect <- as.numeric(mapped[[paste(zic,"KDvCtrl Gene Log2FC")]])
  fdr <- as.numeric(mapped[[paste(zic,"KDvCtrl Gene Adjusted p-value")]])
  printed <- mapped[[paste(zic,"KDvCtrl Gene Sig Label")]]
  pass <- is.finite(fdr) & fdr < .05
  stopifnot(all((effect[pass] > 0) == (printed[pass] == "Enriched in KD")))
  keep <- pass & !is.na(mapped$gid)
  lists[[zic]] <- data.frame(gid = mapped$gid[keep],symbol = mapped$symbol[keep],panel = zic,
      published_effect = effect[keep],direction = ifelse(effect[keep] > 0,"gain","loss"),fdr = fdr[keep])
  cat(zic,sum(pass),"selected,",sum(keep),"mapped\n")
}
write_tsv(bind_rows(lists),"minto_zic_selected_genes.tsv")

# 14i.3  Apply the same gene and animal tests as for the Zhao panels
gene_results <- correlations <- library_results <- list()
state_results <- matched_results <- list()
for (age in stages) {
  population <- filter(effects,stage == age,chrom %in% paste0("chr",1:19),is.finite(bap1))
  libraries <- rna_libraries(age)
  eligible <- eligible_rna(effects,age,libraries)
  state_data <- filter(complete,stage == age)
  all_ids <- state_data$gid
  contrasts <- list()
  for (zic in names(lists)) {
    panel <- lists[[zic]]
    joined <- population %>% left_join(select(panel,gid,direction,published_effect),
                                         by = "gid",relationship = "one-to-one")
    for (cutoff in c(10,50)) {
      frame <- filter(joined,baseline >= cutoff)
      correlations[[length(correlations)+1L]] <- data.frame(stage = age,panel = zic,
        threshold = cutoff,effect_correlations(frame))
      for (sign in c("loss","gain")) {
        fit <- compare_direction(frame,sign,FALSE)
        gene_results[[length(gene_results)+1L]] <- data.frame(
            stage = age,panel = zic,direction = sign,threshold = cutoff,long_genes = FALSE,direction_summary(fit))
      }
    }
    up <- panel$gid[panel$direction == "gain"]
    down <- panel$gid[panel$direction == "loss"]
    for (method in c("unmatched","length_baseline")) {
      strata <- score_cells(eligible$genes,method)
      score <- balance_two_panels(eligible$genes,eligible$log_counts,up,down,strata)
      library_results[[length(library_results)+1L]] <- data.frame(
        stage = age,panel = zic,matching = method,initial_up = score$initial_a,initial_down = score$initial_b,
        used_up = score$used_a,used_down = score$used_b,library_effect(score$score,libraries$metadata))
    }
    # 14i.4  Compare disjoint loss sets on the same complete reference genes
    other <- setdiff(all_ids,union(up,down))
    contrasts[[paste0(zic,"_loss_vs_other")]] <- list(intersect(down,all_ids),other)
    contrasts[[paste0(zic,"_gain_vs_other")]] <- list(intersect(up,all_ids),other)
    for (comparison in c("etv1","brd4")) {
      published_loss <- verified$gid[verified$panel == comparison & verified$direction == "loss"]
      label <- paste0(zic,"_only_minus_",comparison,"_only_loss")
      contrasts[[label]] <- list(setdiff(down,published_loss),setdiff(published_loss,down))
    }
    contrasts[[paste0(zic,"_gain_minus_loss")]] <- list(up,down)
  }
  state_results[[age]] <- bind_rows(lapply(names(contrasts),function(label) {
    pair <- contrasts[[label]]
    fit_two_sets(state_data,age,label,pair[[1]],pair[[2]])
  }))
  selected <- contrasts[!endsWith(names(contrasts),"_vs_other")]
  matched_results[[age]] <- matched_models(state_data,libraries,age,selected)$models
}
write_tsv(bind_rows(gene_results),"minto_zic_selected_direction_metrics.tsv")
write_tsv(bind_rows(correlations),"minto_zic_selected_correlations.tsv")
write_tsv(bind_rows(library_results),"minto_zic_library_models.tsv")
write_tsv(bind_rows(state_results),"minto_zic_specificity_gene_models.tsv")
write_tsv(bind_rows(matched_results),"minto_zic_specificity_library_models.tsv")
