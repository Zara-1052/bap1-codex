# 17_introns/section_17j_control_difference.R
# How much of the FANS gradient difference is already present in controls?
# Unit    One physical FANS library on a common set of genes
# Inputs  16c/d quality and counts, 16j membership, 17h and 17i measured genes
# Outputs 16_external_rna/stages/fans_confirmed/gradient_control_*.tsv
# From research/R in cleave run   Rscript 17_introns/section_17j_control_difference.R

suppressPackageStartupMessages(library(dplyr))
source("17_introns/public_windows.R")
out <- "16_external_rna/stages/fans_confirmed"
tables <- "16_external_rna/tables"
members <- read.delim(file.path(out,"public_contrast_membership.tsv"))
manifest <- read.delim(file.path(tables,"sample_manifest.tsv"),quote = "")
quality <- read.delim(file.path(out,"public_alignment_qc.tsv"),check.names = FALSE)
body <- read.delim(file.path(out,"body_count_qc.tsv"))
gene_common <- read.delim(file.path(out,"raw_fans_bap1_gradient_common.tsv.gz"))$gid
variants <- c(sense = "sense",noclip = "no_clip_or_insertion")

# 17j.1  Assign a common weight to each reused control
# Two shared controls drop out of the difference. The four unique controls
# in each arm contribute four sixths of their own mean.
a <- sample_groups(members,"etv1")
b <- sample_groups(members,"top1_2b")
shared <- intersect(a$control,b$control)
left <- sort(setdiff(a$control,shared),method = "radix")
right <- sort(setdiff(b$control,shared),method = "radix")
stopifnot(length(shared) == 2L,length(a$control) == 6L,length(b$control) == 6L,
          length(a$treated) == 6L,length(b$treated) == 6L)
print(list(shared = shared,Etv1_only = left,Top_only = right))
labels <- manifest %>% filter(assay == "FANS") %>%
  transmute(accession = run_accession,nominal_rep = rep,condition,
    group = case_when(accession %in% shared ~ "shared_control",accession %in% left ~ "Etv_control_only",
      accession %in% right ~ "Top_control_only",accession %in% a$treated ~ "Etv1_KD",
      accession %in% b$treated ~ "Top1_2b_KD",TRUE ~ "other_FANS")) %>%
  left_join(transmute(body,accession = run_accession,
                      opposite_fraction = intronic_deciles_opposite/intronic_deciles_sense),
            by = "accession",relationship = "one-to-one") %>%
  left_join(transmute(quality,accession = run_accession,STAR_strand_ratio = strand_ratio_R2_to_R1),
            by = "accession",relationship = "one-to-one")

# 17j.2  Keep both the external-only and the Bap1-measured populations
# Sum raw flanking tenths before logs. Depth normalization cancels from
# the within-sample gradient. The mean uses identical genes across arms.
results <- scores <- comparisons <- list()
for (variant in names(variants)) {
  positions <- position_score(external_windows(variants[[variant]]))
  file <- if (variant == "sense") "raw_fans_gene_gradients.tsv.gz" else "raw_fans_gene_gradients_noclip.tsv.gz"
  external <- data.table::fread(file.path(out,file),nThread = 1,data.table = FALSE) %>%
    filter(contrast %in% c("etv1","top1_2b"),parent_main,measured)
  genes <- Reduce(intersect,split(external$gid,external$contrast))
  for (population in c("external_parent_main","Bap1_measured_common")) {
    use <- if (population == "Bap1_measured_common") intersect(genes,gene_common) else genes
    use <- sort(use,method = "radix")
    score <- colMeans(positions[use, ])
    control <- arm_comparison(score[left],score[right])
    fields <- c("effect","ci_low","ci_high")
    control[fields] <- control[fields]*length(left)/length(a$control)
    kd <- arm_comparison(score[a$treated],score[b$treated])
    direct <- shared_difference(score,score,a,b)
    etv <- arm_comparison(score[a$treated],score[a$control])
    top <- arm_comparison(score[b$treated],score[b$control])
    stopifnot(abs(kd$effect-control$effect-direct$effect) < 1e-12,
              abs(etv$effect-top$effect-direct$effect) < 1e-12)
    estimates <- list(control_Etv_minus_Top = control,KD_Etv_minus_Top = kd,difference_in_response = direct,
                      Etv1_response = etv,Top1_2b_response = top)
    results[[length(results)+1L]] <- data.frame(variant,population,n_genes = length(use),
                                                 bind_rows(estimates,.id = "contrast"))
    data <- labels[match(names(score),labels$accession), ] %>% mutate(ratio_score = unname(score))
    scores[[length(scores)+1L]] <- data.frame(population,variant,n_genes = length(use),data)
    # Correlate gradients with orientation among the twelve controls only.
    controls <- filter(data,condition == "ctrl")
    for (metric in c("opposite_fraction","STAR_strand_ratio")) {
      x <- controls$ratio_score
      y <- controls[[metric]]
      comparisons[[length(comparisons)+1L]] <- data.frame(population,variant,metric,n_controls = length(x),
              pearson = cor(x,y),spearman = cor(x,y,method = "spearman"))
    }
  }
}
print(filter(bind_rows(results),variant == "sense",population == "external_parent_main"))
readr::write_tsv(bind_rows(results),file.path(out,"gradient_control_decomposition.tsv"),na = "")
readr::write_tsv(bind_rows(scores),file.path(out,"gradient_control_library_scores.tsv"),na = "")
readr::write_tsv(bind_rows(comparisons),file.path(out,"gradient_control_qc_correlations.tsv"))
cat("Saved shared-control decomposition in",out,"\n")
