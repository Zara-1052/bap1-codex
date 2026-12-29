# From research/R in mariner_env run   Rscript verification/rna/check_16e_embedded.R
# A known-answer test using original workbook rows with constructed samples.
suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("16_external_rna/match_columns.R")
np <- reticulate::import("numpy",convert = FALSE)
stream <- np$random$default_rng(7449L)
published <- read.delim("14_perturbations/tables/perturbed_transcripts.tsv.gz",na.strings = c("","NA"))
tx <- read.delim("10_rna/tables/gencode_vM10_transcript_gene.tsv") %>%
  mutate(tx = sub("\\..*$","",transcript_id)) %>% add_count(gene_id,name = "annotated_n_tx") %>%
  select(tx,gene_id,annotated_n_tx)
columns <- c(paste0("ctrl",1:6),paste0("perturbed",1:6))
g <- filter(published,perturbation == "etv1") %>%
  inner_join(tx,by = "tx",relationship = "many-to-one") %>%
  group_by(gene_id) %>% summarise(across(all_of(columns),mean),.groups = "drop")
ctrl <- paste0("embedded_ctrl",1:6)
kd <- paste0("embedded_etv1_",1:6)
other <- paste0("unrelated_ctrl",7:12)
baseline <- rowMeans(g[columns[1:6]])
observed <- as.matrix(g[columns])+3
colnames(observed) <- c(ctrl,kd)
unrelated <- matrix(reticulate::py_to_r(stream$normal(0,1,as.integer(6*nrow(g)))),ncol = 6)+baseline+3
colnames(unrelated) <- other
log_cpm <- cbind(observed,unrelated)
rownames(log_cpm) <- g$gene_id
qc <- data.frame(run_accession = c(ctrl,other,kd),condition = rep(c("ctrl","etv1"),c(12,6)),
                 assay = "FANS",rep = c(1:12,1:6))
result <- match_panel("etv1","all_genes",published,tx,log_cpm,qc)
print(result$summary)
expected <- rowMeans(g[columns[7:12]])-baseline
stopifnot(nrow(result$candidates) == 924L,identical(result$samples$accession,c(ctrl,kd)),
          abs(result$summary$mean_control_corr-1) < 1e-12,result$summary$effect_pearson > .95,
          max(abs(result$effects$reprocessed_log_cpm_effect-expected[match(result$effects$gene_id,g$gene_id)])) < 1e-12)
cat("Constructed controls and treatments recovered from 924 candidate subsets.\n")
