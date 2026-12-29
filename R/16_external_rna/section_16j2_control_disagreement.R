# 16_external_rna/section_16j2_control_disagreement.R
# Why did the initial Top1/Top2b assignment stop, and what do the alternative controls change?
# Unit    A control library in each feature set, then a gene in an external count model
# Inputs  16e fingerprints, 16i rankings, 16j assignments and the twelve Top1/Top2b fits from 16k
# Outputs 16_external_rna/tables/{feature_set_controls,alternative_control_calls}.tsv
# After 16k, from research/R in mariner_env run
# Rscript 16_external_rna/section_16j2_control_disagreement.R

suppressPackageStartupMessages(library(dplyr))
root <- "16_external_rna"
tables <- file.path(root,"tables")
stage <- file.path(root,"stages","fans_confirmed")
labels <- read.delim(file.path(tables,"public_contrast_membership_pre_slc.tsv"))
manifest <- read.delim(file.path(tables,"sample_manifest.tsv"))
controls <- filter(manifest,assay == "FANS",condition == "ctrl") %>% arrange(rep)
stopifnot(identical(controls$rep,1:12),!anyDuplicated(controls$run_accession))
as_set <- function(x) strsplit(x,";",fixed = TRUE)[[1L]]
body <- read.delim(file.path(stage,"published_fingerprint_summary_body.tsv"))
exons <- read.delim(file.path(stage,"published_fingerprint_summary.tsv"))
matches <- bind_rows(mutate(body,measure = "body"),mutate(exons,measure = "exon")) %>%
  filter(panel %in% c("etv1","top1_2b"))

# 16j2.1  Reconstruct the historical agreement requirement
# At this point the Slc8a1 samples had no assigned contrast. The body
# assignments took precedence, with the same all-gene controls required
# in the exons. Within the body results any disagreement halted the run.
membership <- lapply(seq_len(nrow(matches)),function(i) {
  record <- matches[i, ]
  selected <- as_set(record$controls)
  same_panel <- matches$panel == record$panel
  anchor <- matches$controls[same_panel & matches$measure == "body" & matches$selection == "all_genes"]
  stopifnot(length(anchor) == 1L,length(selected) == 6L,!anyDuplicated(selected),
            all(selected %in% controls$run_accession))
  data.frame(record[c("panel","measure","selection","n_genes")],rep = controls$rep,
             run_accession = controls$run_accession,in_list = controls$run_accession %in% selected,
             in_all_gene_body = controls$run_accession %in% as_set(anchor),row.names = NULL)
}) %>% bind_rows() %>% mutate(affected = in_list != in_all_gene_body)
summary <- membership %>% group_by(panel,measure,selection,n_genes) %>%
  summarise(replaced = sum(affected & in_all_gene_body),chosen = paste(rep[in_list],collapse = ","),
            .groups = "drop")
print(summary)
stopped <- filter(summary,measure == "body",replaced > 0)
if (nrow(stopped)) cat("Historical stop for",unique(stopped$panel),"\n")
print(filter(membership,measure == "body",panel == "top1_2b",affected))
readr::write_tsv(membership,file.path(tables,"feature_set_controls.tsv"))

# 16j2.2  Check the separate pooled measurement
# The deposited tracks and individual RNA libraries represent the same
# experiment. The 80 rankings test sensitivity to a series of assumptions.
winners <- read.delim(file.path(tables,"control_panel_ranks.tsv")) %>% filter(size == 6L,rank == 1L)
main <- filter(labels,contrast == "top1_2b",condition == "control")$run_accession
single <- filter(labels,contrast == "top1_2b_alt_fingerprint",condition == "control")$run_accession
panel <- filter(membership,measure == "body",panel == "top1_2b",in_list)
stopifnot(setequal(main,filter(panel,selection == "all_genes")$run_accession),
          setequal(single,filter(panel,selection == "single_reported_tx")$run_accession),
          all(vapply(winners$controls,function(x) setequal(as_set(x),main),logical(1))))
cat(nrow(winners),"first-place sets agree with the primary fit.\n")

# 16j2.3  Compare the recorded fits, retaining the unmatched genes
# Each contrast filters and adjusts its own tested family. Count a switch
# at 1% only among genes tested in both. The alternatives came from the
# reported-transcript subset, the last six numbered controls, or all 12.
variants <- c("top1_2b_alt_fingerprint","top1_2b_metadata_last6","top1_2b_all12")
read_fit <- function(measure,comparison) {
  path <- file.path(root,"models",measure,paste0(comparison,"_effects.tsv.gz"))
  d <- read.delim(path) %>% select(gene_id,logFC,FDR,QL_FDR)
  stopifnot(!anyNA(d),!anyDuplicated(d$gene_id))
  d
}
matched_effects <- function(measure,alternative) {
  first <- read_fit(measure,"top1_2b")
  second <- read_fit(measure,alternative)
  full_join(first,second,by = "gene_id",suffix = c("_main","_alt"),relationship = "one-to-one")
}
example <- matched_effects("exon",variants[1])
print(head(filter(example,is.na(logFC_main) | is.na(logFC_alt))))
print(head(filter(example,(FDR_main < .01) != (FDR_alt < .01))))
compare_control_choice <- function(measure,alternative) {
  genes <- matched_effects(measure,alternative)
  included <- filter(genes,complete.cases(genes))
  data.frame(measure,alternative,main_only = sum(is.na(genes$logFC_alt)),
    alternative_only = sum(is.na(genes$logFC_main)),both = nrow(included),
    log2FC_r = cor(included$logFC_main,included$logFC_alt),
    changed_sign = sum(sign(included$logFC_main) != sign(included$logFC_alt)),
    lrt_lost = sum(included$FDR_main < .01 & included$FDR_alt >= .01),
    lrt_gained = sum(included$FDR_main >= .01 & included$FDR_alt < .01),
    ql_lost = sum(included$QL_FDR_main < .01 & included$QL_FDR_alt >= .01),
    ql_gained = sum(included$QL_FDR_main >= .01 & included$QL_FDR_alt < .01))
}
comparisons <- expand.grid(measure = c("exon","body","introns"),alternative = variants,
                           stringsAsFactors = FALSE)
calls <- bind_rows(Map(compare_control_choice,comparisons$measure,comparisons$alternative))
print(calls)
readr::write_tsv(calls,file.path(tables,"alternative_control_calls.tsv"))
cat("Saved control memberships and matched-fit summaries under",tables,"\n")
