# 16_external_rna/section_16h_pooled_effects.R
# How sensitive is the pooled gene response to the choice of control track?
# Unit    A gene and one knockdown/control or developmental track pair
# Inputs  16b gene coordinates and 16f2 imported track means
# Outputs 16_external_rna/tables/coverage_*_vs_*.tsv.gz and coverage_offsets.tsv
# From research/R in cleave run   Rscript 16_external_rna/section_16h_pooled_effects.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/pooled_effects.R")
out <- "16_external_rna/tables"
measurements <- "16_external_rna/imported"
annotation <- read.delim(file.path(out,"coverage_gene_annotation.tsv.gz"),quote = "")
controls <- c("ctrl_1","ctrl_2","ctrl_3")
perturbations <- c("etv1","top1_2b","slc8a1")
series <- c(controls,perturbations,"ctrl","brd4","d4","d8")
tracks <- lapply(setNames(series,series),read_signal,dir = measurements)
stopifnot(!anyDuplicated(annotation$gene_id))

# 16h.1  Inspect the Etv1 comparison before generalizing
# The pooled files can differ in amplitude. Among non-overlapping coding
# genes with both signals >= 1, the median exon log2 ratio provides the
# offset for every gene. Correct both priors by this same offset.
etv1 <- paired_signal(tracks$ctrl_1,tracks$etv1,annotation)
eligible <- filter(etv1,biotype == "protein_coding",!overlap_other_gene,
                   ctrl_exon_union >= 1,kd_exon_union >= 1)
offset <- median(log2(eligible$kd_exon_union/eligible$ctrl_exon_union))
stopifnot(all(etv1$exon_median_offset == offset))
cat(nrow(eligible),"reference genes, exon offset",offset,"log2 units\n")
print(etv1 %>% filter(gene_symbol %in% c("Etv1","Bap1","Brd4","Top1","Top2b")) %>%
        select(gene_symbol,ctrl_exon_union,kd_exon_union,lfc_exon_union_pc1,
               lfc_exon_union_pc1_median_centered,intronic_gradient_pc0))

# 16h.2  Try all three FANS controls for each perturbation
# Keep normal CD1 day 8 minus day 4 separate from Brd4 knockdown minus
# control. Pooled tracks provide one measurement per condition. They cannot
# estimate between-library variation.
pairs <- expand.grid(kd = perturbations,control = controls,stringsAsFactors = FALSE) %>%
  mutate(pair = paste(kd,"vs",control,sep = "_"))
pairs <- bind_rows(pairs,data.frame(kd = c("brd4","d8"),control = c("ctrl","d4"),
                     pair = c("brd4_vs_trap_ctrl","trap_normal_d8_vs_d4")))
offsets <- lapply(seq_len(nrow(pairs)),function(i) {
  pair <- pairs[i, ]
  estimates <- if (i == 1L) etv1 else paired_signal(tracks[[pair$control]],tracks[[pair$kd]],annotation)
  file <- file.path(out,paste0("coverage_",pair$pair,".tsv.gz"))
  readr::write_tsv(estimates,file,na = "",num_threads = 1)
  cat(file,nrow(estimates),"genes\n")
  data.frame(pair,offset = estimates$exon_median_offset[1],reference_genes = estimates$n_offset_genes[1],
             available_pc0 = sum(is.finite(estimates$intronic_gradient_pc0)),
             available_pc1 = sum(is.finite(estimates$intronic_gradient_pc1)))
})
offsets <- bind_rows(offsets)
print(offsets)
readr::write_tsv(offsets,file.path(out,"coverage_offsets.tsv"))
