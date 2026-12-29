# 16_external_rna/pooled_effects.R
# Compare signal at identical bases between pooled tracks. 16g works through
# the transcript example and 16h the M10 gene example. Individual-library
# counts are analyzed separately and carry the biological uncertainty.

read_signal <- function(label,kind = "gene",dir = "16_external_rna/coverage") {
  x <- readRDS(file.path(dir,paste0(kind,"_",label,".rds")))
  stopifnot(!anyDuplicated(x[c("gene_id","feature")]))
  tidyr::pivot_wider(select(x,gene_id,feature,mean_signal),
                     names_from = feature,values_from = mean_signal,names_sort = TRUE)
}

# Work in log2 units. A zero plus a zero pseudocount has no finite log
# response. Missing signal from an absent genomic feature stays missing.
log_response <- function(kd,ctrl,prior) {
  usable <- which(kd + prior > 0 & ctrl + prior > 0)
  effect <- rep(NA_real_,length(kd))
  effect[usable] <- log2((kd[usable]+prior)/(ctrl[usable]+prior))
  effect
}

# Center *all* measured features by the same control-relative median
# response among non-overlapping coding genes with exon signal >= 1.
paired_signal <- function(ctrl,kd,annotation) {
  features <- c("exon_union","intron_only","full_body","body5p","body3p","body5p_intronic","body3p_intronic")
  values <- annotation %>%
    inner_join(rename_with(ctrl,~paste0("ctrl_",.x),-gene_id),by = "gene_id",relationship = "one-to-one") %>%
    inner_join(rename_with(kd,~paste0("kd_",.x),-gene_id),by = "gene_id",relationship = "one-to-one")
  stopifnot(nrow(values) == nrow(annotation))
  for (feature in features) {
    x <- values[[paste0("ctrl_",feature)]]
    y <- values[[paste0("kd_",feature)]]
    values[[paste0("lfc_",feature,"_pc1")]] <- log_response(y,x,1)
    values[[paste0("lfc_",feature,"_pc0")]] <- log_response(y,x,0)
  }
  anchor <- with(values,biotype == "protein_coding" & !overlap_other_gene &
                        ctrl_exon_union >= 1 & kd_exon_union >= 1)
  offset <- median(values$lfc_exon_union_pc0[anchor])
  for (field in grep("^lfc_",names(values),value = TRUE)) {
    values[[paste0(field,"_median_centered")]] <- values[[field]]-offset
  }
  for (pc in c("pc1","pc0")) {
    values[[paste0("intronic_gradient_",pc)]] <-
      values[[paste0("lfc_body3p_intronic_",pc)]]-values[[paste0("lfc_body5p_intronic_",pc)]]
    values[[paste0("body_gradient_",pc)]] <-
      values[[paste0("lfc_body3p_",pc)]]-values[[paste0("lfc_body5p_",pc)]]
  }
  values$exon_median_offset <- offset
  values$n_offset_genes <- sum(anchor)
  values
}
