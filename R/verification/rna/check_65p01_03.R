# From research/R   Rscript verification/rna/check_65p01_03.R
source("verification/rna/meth_panel_checks.R")
handoff <- file.path(replay5,"handoff")
checks <- list()
for (file in list.files(handoff)) {
  current <- read_panel_file(file)
  target <- read4(file,handoff)
  key <- if (grepl("cg_",file)) c("chrom","start","end","gene") else
    if (startsWith(file,"60_")) c("definition","GST_group","mark") else
    if (startsWith(file,"74_exclusive")) c("is_neuronal","cg_coordination","GST_nearest_gain") else
    if (startsWith(file,"74_pairwise")) "comparison" else "gene"
  checks[[file]] <- compare_sheet(current,target,file,key,
    signed=c("mc_diff","hmc_diff","mecp2_nearest_fold","mecp2_weighted_fold","mean","median"),
    hits=c("mc_q","hmc_q","mecp2_nearest_fdr","p_value"))
  for (field in intersect(names(current),c("mc_q","hmc_q","mecp2_nearest_fdr","p_value"))) {
    checks[[paste(file,field)]] <- compare_sheet(current[c(key,field)],target[c(key,field)],
       paste(file,field),key,atol=0,rtol=1e-8,hits=field,signed=field)
  }
}
legacy <- file.path(assay_tables,"legacy86")
ub <- read.delim(file.path(legacy,"gene_ub.tsv.gz"))
old <- read.delim(file.path(dirname(modality),"data/k119ub_gene_signal.tsv"))
checks$ub <- compare_sheet(ub,old,"K119ub profiles","symbol",atol=0,rtol=0)
marks <- as.data.frame(readRDS(file.path(legacy,"gene_marks.rds"))$genes)
old <- read.delim(file.path(lab_tables,"diffbind_gene_level_all_marks.tsv"),quote="")
checks$histones <- compare_sheet(marks[names(old)],old,"diffbind and DNA","gene",
    hits=grep("_q$|_fdr$",names(old),value=TRUE),signed=grep("_diff$|_fold$",names(old),value=TRUE))
roster <- unique(read.delim("70_purkinje/tables/neuronal_mappings.tsv.gz")$symbol)
checks$neuronal <- compare_sheet(data.frame(gene=roster),
    read.delim(file.path(lab_tables,"72_neuronal_gene_set_go_derived.tsv")),"GO neuronal","gene")
p <- read_panel_file("nearest_candidates.tsv.gz")
genes <- read.delim(file.path(legacy,"GST_genes.tsv.gz"))
ties <- as.data.frame(table(p$gene))
names(ties) <- c("gene","nearest_ties")
ties$nearest <- p$input_row[match(ties$gene,p$gene)]
checks$ties <- compare_sheet(ties,genes[names(ties)],"nearest tie choice","gene")
finish5(checks,"01_03")
