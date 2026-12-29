# 16_external_rna/public_models.R
# Inputs common to the gene-level and biological-library comparisons.
# The chronological panel order matters for the original bootstrap stream.
# See the first explicit comparison in section_16m_unselected_genes.R.

rna_ages <- c("adult","adult_salmon","p12")
rna_autosomes <- paste0("chr",1:19)
rna_panels <- c("etv1","top1_2b","brd4")
normal_terms <- paste0(c("P7_diff2_vs_GCP","P14_defined_vs_diff2","adult_vs_P14_defined"),"_logFC")
specificity_terms <- c("P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity")

# Return one count estimate per stable gene ID, retaining order. For the
# early four-run smoke test the Etv1 label refers to only two samples per arm.
public_matrix <- function(measure,panel,table = "effects",stage = "TRAP_KD",root = "16_external_rna/models") {
  if (stage == "implementation_check") root <- file.path(root,stage)
  path <- file.path(root,measure,paste0(panel,"_",table,".tsv.gz"))
  x <- data.table::fread(path,nThread = 1,data.table = FALSE)
  ids <- sub("\\..*$","",x$gene_id)
  if (anyDuplicated(ids)) stop("Repeated gene ",ids[anyDuplicated(ids)]," in ",path)
  if (table == "logCPM") {
    result <- as.matrix(x[-1])
    rownames(result) <- ids
    return(result)
  }
  x$gid <- ids
  x
}

# Start with the first saved model. The confirmed FANS stage still had
# the provisional files in the same directory. Brd4 was added last.
public_tables <- function(stage,measure) {
  comparisons <- "etv1_provisional"
  if (stage %in% c("fans_confirmed","TRAP_KD")) {
    labels <- read.delim("16_external_rna/stages/fans_confirmed/public_contrast_membership.tsv")
    comparisons <- c(comparisons,unique(labels$contrast))
  }
  if (stage == "TRAP_KD" && measure == "exon") comparisons <- c(comparisons,"brd4")
  lapply(setNames(comparisons,comparisons),function(panel) public_matrix(measure,panel,stage = stage))
}

bap1_genes <- function() {
  effects <- read.delim("14_perturbations/tables/bap1_three_measurements.tsv.gz",quote = "",na.strings = c("","NA"))
  stopifnot(!anyDuplicated(effects[c("stage","gid")]))
  filter(effects,chrom %in% rna_autosomes,biotype == "protein_coding",is.finite(bap1))
}
normal_genes <- function() {
  x <- data.table::fread("15_cell_identity/tables/sepp_gene_reference.tsv.gz",nThread = 1,data.table = FALSE)
  stopifnot(!anyDuplicated(x$gid))
  x[c("gid",normal_terms,specificity_terms)]
}
overlap_flags <- function() {
  d <- read.delim("16_external_rna/tables/coverage_gene_annotation.tsv.gz")
  transmute(d,gid = gene_id_unversioned,overlap_other_gene)
}
