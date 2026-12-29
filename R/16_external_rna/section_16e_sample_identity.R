# 16_external_rna/section_16e_sample_identity.R
# Which deposited libraries match the publisher's knockdown and control columns?
# Unit    A published transcript, a versioned gene, then one library assignment
# Inputs  10a genes and transcripts, 14a/b workbook mapping, 16c/d count matrices
# Outputs 16_external_rna/stages/*/published_fingerprint_* and candidate rankings
# From research/R in cleave run   Rscript 16_external_rna/section_16e_sample_identity.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/match_columns.R")
rna <- "10_rna/tables"
panel_dir <- "14_perturbations/tables"
counts <- "16_external_rna/tables"
stages <- "16_external_rna/stages"
pseudocount <- .25
selections <- c("all_genes","single_reported_tx","single_annotated_tx")
panels <- c("etv1","top1_2b","brd4")
read_tsv <- function(path) read.delim(path,quote = "",check.names = FALSE,na.strings = c("","NA"))

# 16e.1  Resolve parent genes before using a sample's expression
# One transcript can be reported under more than one perturbation. Each
# verified transcript maps to at most one versioned M10 gene.
published <- read_tsv(file.path(panel_dir,"perturbed_transcripts.tsv.gz"))
mapped <- read_tsv(file.path(panel_dir,"published_transcript_crosswalk.tsv.gz")) %>%
  filter(panel_type == "supplement_table3",!is.na(verified_gid)) %>% distinct(tx,verified_gid)
genes <- read_tsv(file.path(rna,"gencode_vM10_genes_bed_coordinates.tsv"))
all_tx <- read_tsv(file.path(rna,"gencode_vM10_transcript_gene.tsv"))
number <- count(all_tx,gene_id,name = "annotated_n_tx")
tx <- mapped %>%
  inner_join(genes,by = c("verified_gid" = "gene_id_unversioned"),relationship = "many-to-one") %>%
  left_join(number,by = "gene_id",relationship = "many-to-one") %>%
  select(tx,gene_id,annotated_n_tx)
unassigned <- anti_join(published,tx,by = "tx")
print(count(unassigned,perturbation))
stopifnot(!anyDuplicated(tx$tx),!anyNA(tx$annotated_n_tx))
readr::write_tsv(unassigned,file.path(counts,"fingerprint_unassigned.tsv"),na = "")

# 16e.2  Work through the six published Etv1 controls against all twelve FANS
# controls. A candidate panel is scored after centering each gene within
# that panel. Maximize one-to-one column agreement among 924 possible panels.
to_log_cpm <- function(path) {
  d <- data.table::fread(path,data.table = FALSE,nThread = 1)
  x <- as.matrix(d[-1])
  rownames(x) <- d$gene_id
  log2(sweep(1e6*x,2,colSums(x),"/")+pseudocount)
}
exon <- to_log_cpm(file.path(counts,"star_counts_primary.tsv.gz"))
body <- to_log_cpm(file.path(counts,"body_counts_body.tsv.gz"))
qc <- read_tsv(file.path(stages,"fans_confirmed","public_alignment_qc.tsv"))
example <- match_panel("etv1","all_genes",published,tx,exon,qc)
print(example$samples)
print(head(arrange(example$candidates,rank),3))
print(round(example$controls,3))
cat(nrow(example$effects),"eligible genes\n")

# 16e.3  Test transcript restrictions and replace exon counts with whole bodies
# Keep the first six controls as a separate historical population. Matching
# a column among six candidates cannot distinguish another subset. A change
# in eligible gene count can occur because detection uses all controls.
match_stage <- function(qc,log_cpm,stage,suffix) {
  combinations <- expand.grid(selection = selections,panel = panels,stringsAsFactors = FALSE)
  comparisons <- lapply(seq_len(nrow(combinations)),function(i) {
    match_panel(combinations$panel[i],combinations$selection[i],published,tx,log_cpm,qc)
  })
  for (type in c("summary","samples","effects","candidates","eligibility")) {
    rows <- bind_rows(lapply(comparisons,"[[",type))
    large <- type %in% c("effects","candidates","eligibility")
    filename <- paste0("published_fingerprint_",type,suffix,".tsv",if (large) ".gz" else "")
    readr::write_tsv(rows,file.path(stages,stage,filename),na = "",num_threads = 1)
    if (type == "summary") print(select(rows,panel,selection,n_genes,mean_control_corr,second_subset_score))
  }
}
for (stage in c("fans_provisional","fans_confirmed","TRAP_KD")) {
  cat(stage,"\n")
  cohort <- read_tsv(file.path(stages,stage,"public_alignment_qc.tsv"))
  match_stage(cohort,exon,stage,"")
  match_stage(cohort,body,stage,"_body")
}
cat("Sample assignments, all candidate scores and eligible genes saved under",stages,"\n")
