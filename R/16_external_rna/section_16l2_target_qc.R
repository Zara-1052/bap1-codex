# 16_external_rna/section_16l2_target_qc.R
# Are knockdown targets and the original Bap1 candidates measurable in each assay?
# Unit    A public run × gene, then one tested gene per external contrast
# Inputs  10a GENCODE genes, 14c/i candidates, 16c/d counts and 16k external fits
# Outputs 16_external_rna/stages/*/public_candidate_{library_counts,contrasts}.tsv
# From research/R in cleave run   Rscript 16_external_rna/section_16l2_target_qc.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
out <- "16_external_rna/stages"
tables <- "16_external_rna/tables"
files <- c(exon = "star_counts_primary.tsv.gz",body = "body_counts_body.tsv.gz",
           introns = "body_counts_introns.tsv.gz")
initial <- read.delim("14_perturbations/tables/candidate_selected_effects.tsv",quote = "")
literature <- read.delim("14_perturbations/literature_panel.tsv",quote = "")
requested <- unique(c(initial$symbol,literature$symbol,"Slc8a1","Ubash3b","Rgs6","Bdnf","St8sia5","Tspan9"))
genes <- read.delim("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv",quote = "")
candidates <- filter(genes,gene_symbol %in% requested) %>% select(gene_id,gene_id_unversioned,gene_symbol)
print(setdiff(requested,candidates$gene_symbol))

# 16l2.1  Measure CPM over the full count universe, before expression filtering
# Exon, whole-body and masked intronic assignments have different totals.
# The restricted intronic matrix can lack a candidate entirely.
candidate_counts <- function(measure,meta) {
  d <- data.table::fread(file.path(tables,files[[measure]]),data.table = FALSE,nThread = 1)
  runs <- intersect(names(d),meta$run_accession)
  total <- colSums(d[runs])
  selected <- d[d$gene_id %in% candidates$gene_id,c("gene_id",runs)]
  values <- tidyr::pivot_longer(selected,all_of(runs),names_to = "run_accession",values_to = "raw_count")
  values %>% mutate(CPM = 1e6*raw_count/total[run_accession]) %>%
    inner_join(candidates,by = "gene_id",relationship = "many-to-one") %>%
    left_join(select(meta,run_accession,assay,condition,rep),by = "run_accession",relationship = "many-to-one")
}

# 16l2.2  Keep the initial panel visible after additional libraries arrive
# The two Etv1 labels have identical physical samples. The public count
# summary remains separate from the filtered and TMM-normalized fits.
for (stage in c("fans_provisional","fans_confirmed","TRAP_KD")) {
  meta <- read.delim(file.path(out,stage,"public_alignment_qc.tsv"))
  counts <- effects <- list()
  for (measure in names(files)) {
    name <- if (measure == "introns") "filtered_intronic" else measure
    counts[[measure]] <- mutate(candidate_counts(measure,meta),measure = name)
    contrasts <- public_tables(stage,measure)
    effects[[measure]] <- bind_rows(lapply(names(contrasts),function(label) {
      contrasts[[label]] %>% select(-gid) %>%
        inner_join(candidates,by = "gene_id",relationship = "many-to-one") %>%
        mutate(contrast = label,measure = name)
    }))
  }
  measured <- bind_rows(counts)
  tested <- bind_rows(effects)
  print(count(measured,measure,assay))
  print(filter(tested,contrast %in% c("etv1","top1_2b","brd4"),gene_symbol %in% c("Etv1","Top1","Top2b","Brd4"),
               measure == "exon") %>% select(contrast,gene_symbol,logFC,FDR,QL_FDR))
  readr::write_tsv(measured,file.path(out,stage,"public_candidate_library_counts.tsv"))
  readr::write_tsv(tested,file.path(out,stage,"public_candidate_contrasts.tsv"))
  cat(stage,nrow(tested),"candidate tests\n")
}
