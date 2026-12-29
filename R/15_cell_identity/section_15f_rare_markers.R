# 15_cell_identity/section_15f_rare_markers.R
# Did the bulk-expression filter discard the most UBC-specific genes?
# Unit    One panel measurement in a Bap1 library
# Inputs  15e atlas fractions, 10d pre-filter and normalized RNA estimates
# Outputs 15_cell_identity/tables/strong_* and unfiltered_*
# From research/R in cleave run   Rscript 15_cell_identity/section_15f_rare_markers.R

suppressPackageStartupMessages(library(dplyr))
source("15_cell_identity/atlas_models.R")
rna <- "10_rna/tables"
out <- "15_cell_identity/tables"
info <- read.delim(file.path(out,"gene_context.tsv.gz"),na.strings = c("","NA"),quote = "")
metadata <- read.delim(file.path(rna,"public_rnaseq_biology.tsv"))
metadata$stratum <- adult_sample_strata(metadata)
write_tsv <- function(x,name) {
  readr::write_tsv(x,file.path(out,paste0(name,".tsv")),num_threads = 1,na = "")
  cat(name,nrow(x),"rows\n")
}

# 15f.1  Define the alternative panels from the atlas alone
# Require a majority of recovered molecules from UBCs or high detection
# in at least 350 UBCs. The two rules pick overlapping lists.
majority <- filter(info,det_UBC >= 20,frac_UBC > .5,biotype == "protein_coding")
six <- filter(info,det_UBC >= 350,frac_UBC >= .45)
panels <- list(above_half = majority,six = six)
print(select(majority,gene,det_UBC,frac_UBC,p12_baseMean,adult_baseMean,eligible))
print(six$gene)

# 15f.2  Diagnose filtering and the order of aggregation
# Use only available normalized counts. Sum first for an abundance-weighted
# response or log-transform first to give each gene equal weight.
retained <- measures <- effects <- list()
for (age in c("adult","p12")) {
  m <- filter(metadata,stage == age)
  counts <- read.delim(file.path(rna,paste0("salmon_",age,"_adjusted_normalized_counts.tsv")),row.names = 1)
  eomes <- log2(1 + as.numeric(counts[info$gene_id[info$gene == "Eomes"],m$accession]))
  for (name in names(panels)) {
    group <- panels[[name]]
    aligned <- counts[match(group$gene_id,rownames(counts)),m$accession]
    use <- group$gene_id %in% rownames(counts)
    cat(age,name,"excluded by the gene count filter",toString(group$gene[!use]),"\n")
    retained[[length(retained)+1L]] <- data.frame(group,aligned,stage = age,group = name,row.names = NULL)
    observed <- as.matrix(aligned[use, ,drop = FALSE])
    stopifnot(!anyNA(observed))
    scores <- list(sum = log2(1 + colSums(observed)), mean_log = colMeans(log2(1 + observed)))
    for (method in names(scores)) {
      y <- scores[[method]]
      measures[[length(measures)+1L]] <- data.frame(m,group = name,method,score = y,eomes,row.names = NULL)
      for (contrast in c("panel","Eomes_minus_panel")) {
        score <- if (contrast == "panel") y else eomes-y
        effects[[length(effects)+1L]] <- data.frame(stage = age,group = name,n = sum(use),n_atlas = nrow(group),
          method,contrast,mean_aggregate = mean(colSums(observed)),score_model(score,m))
      }
    }
  }
}
write_tsv(bind_rows(retained),"strong_markers")
write_tsv(bind_rows(measures),"strong_scores")
write_tsv(bind_rows(effects),"strong_effects")

# 15f.3  Return to counts before DESeq2 filtering
# Sum all panel transcripts at gene level, then express each sum as a fraction
# of total assigned fragments (CPM) or total length-normalized expression (TPM).
fragments <- read.delim(file.path(rna,"salmon_all_estimated_gene_fragments.tsv"),row.names = 1)
tpm <- read.delim(file.path(rna,"salmon_all_gene_tpm.tsv"),row.names = 1)
stopifnot(setequal(names(fragments),metadata$accession),all(abs(colSums(tpm)-1e6) < 10))
raw_scores <- raw_fits <- gene_totals <- list()
for (age in c("adult","p12")) {
  m <- filter(metadata,stage == age)
  for (label in c("six","above_half")) {
    group <- panels[[label]]
    stopifnot(all(group$gene_id %in% rownames(fragments)))
    raw <- fragments[group$gene_id,m$accession]
    abundance <- tpm[group$gene_id,m$accession]
    gene_totals[[length(gene_totals)+1L]] <- data.frame(
      stage = age,panel = label,gene = group$gene,frac_UBC = group$frac_UBC,frac_Granule = group$frac_Granule,
      ctrl_raw = rowSums(raw[m$condition == "ctrl"]),mut_raw = rowSums(raw[m$condition == "mut"]))
    scores <- list(log_CPM = log2(1e6 * colSums(raw) / colSums(fragments[m$accession]) + .01),
                   log_TPM = log2(colSums(abundance) + .01))
    for (metric in names(scores)) {
      y <- scores[[metric]]
      raw_fits[[length(raw_fits)+1L]] <- data.frame(stage = age,panel = label,n = nrow(group),
        metric,score_model(y,m))
      raw_scores[[length(raw_scores)+1L]] <- data.frame(m,panel = label,metric,value = y,
        aggregate_fragments = colSums(raw),aggregate_tpm = colSums(abundance),row.names = NULL)
    }
  }
}
print(bind_rows(raw_fits))
write_tsv(bind_rows(raw_fits),"unfiltered_effects")
write_tsv(bind_rows(raw_scores),"unfiltered_scores")
write_tsv(bind_rows(gene_totals),"unfiltered_gene_totals")
