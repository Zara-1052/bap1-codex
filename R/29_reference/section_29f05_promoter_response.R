# 29_reference/section_29f05_promoter_response.R
# How do Bap1 responses differ at promoters classified in normal development or Kdm6b loss?
# Unit    a unique clean vM25 coding-gene TSS and its matched workbook or age-adjusted RNA record
# Inputs  29b1–2 promoter measurements, 29f03 names and 29f04 normal signals, 10e and 11 workbook RNA
# Outputs 29_reference/tables/ published_gene, published_summary, RNA exceptions and measurements by chromosome set
# From research/R in mariner_env run
# Rscript 29_reference/section_29f05_promoter_response.R

library(data.table)
setDTthreads(1L)
source("29_reference/reference_alignment.R")
out <- public_root
reference <- readRDS(file.path(out,"external_me3.rds"))
promoters <- landmark_set("genes","tss","all")
assignments <- fread(file.path(out,"ramesh_gene_map.tsv.gz"),na.strings=c("NA",""))
workbooks <- c(wb="adult_genes.tsv",young="p12_tads_genes.tsv",young_alt="p12_early_modality_genes.tsv")
labels <- c("wt_me3","wt_direction","kdm_me3","kdm_rna","invitro_me3","zic_kdm_gain","zic_wt_loss")

# 29f05.1  Make the reference-to-annotation mapping auditable ----
# A promoter needs a unique clean gene symbol, a clean TSS window
# and a valid full gene. Missing external assignments are retained.
duplicates <- promoters[ambiguous_symbol==TRUE]
x <- promoters[ambiguous_symbol==FALSE]
stopifnot(!anyDuplicated(x$name),!anyDuplicated(assignments$name))
lost <- assignments[!x,on="name"]
write_precise(lost,file.path(out,"unmatched_promoters.tsv"))
fwrite(duplicates[,.(landmark,ensembl,name,chrom,tss)],file.path(out,"ambiguous_promoters.tsv"),sep="\t")
d <- add_public_me3(x,reference)
d <- merge(d,assignments,by="name",all.x=TRUE,sort=FALSE)
stopifnot(identical(x$landmark,d$landmark))
cat(nrow(d),"promoters,",nrow(duplicates),"ambiguous symbols and",nrow(lost),"unmatched reference rows\n")

# 29f05.2  Distinguish workbook symbols from the corrected gene IDs ----
# Keep only unique workbook names. The exon-count comparison instead
# requires a unique unversioned Ensembl ID in the coding panel.
exceptions <- list()
for (label in names(workbooks)) {
  wb <- read_genes(file.path(book_root,workbooks[[label]]))
  valid <- unique_symbols(wb)
  legacy <- wb[!gene_symbol %in% valid$gene_symbol,.(gene_symbol)]
  exceptions[[label]] <- legacy
  index <- match(d$name,valid$gene_symbol)
  cols <- paste0(label,c("_mean","_d","_q"))
  d[,(cols):=list(valid$baseMean[index],valid$log2FoldChange[index],valid$padj[index])]
  if (label=="wb") {
    control <- grep("^ctrl",names(valid),value=TRUE)
    d[,RNA_ctrl:=log2(1+rowMeans(valid[index,control,with=FALSE]))]
  }
}
te <- te_by_id()
d[,te_d:=te$log2FoldChange[match(ensembl,te$gene_id_unversioned)]]
d[,lnref:=log1p(nref)]
print(d[,.(n=.N,workbook=sum(is.finite(wb_d)),adjusted=sum(is.finite(te_d)),
             wt_me3=sum(!is.na(wt_me3)),kdm_me3=sum(!is.na(kdm_me3))),by=held])
fwrite(rbindlist(exceptions,idcol="source"),file.path(out,"conflicting_workbook_symbols.tsv"),sep="\t")
saveRDS(d,file.path(out,"promoter_measures.rds"))

# 29f05.3  Keep the recorded asymmetry in reference-CpG eligibility ----
# The four general groups require a reference CpG. The published
# gene sets use their label directly. Retain marker-specific finite
# counts because a missing RNA or DNA value is not a measured zero.
groups <- function(g) {
  base <- g$nref>=1L
  sets <- list(all=base,active=base & g$epi_ac,active_gain=base & g$epi_ac & g$ub_gain,
               H3K27me3_up=base & g$me3_gain)
  for (term in labels) for (level in unique(na.omit(g[[term]]))) {
    key <- paste(term,level,sep="_")
    in_group <- !is.na(g[[term]]) & g[[term]]==level
    sets[[key]] <- in_group
    if (term %in% c("wt_direction","kdm_me3")) {
      sets[[paste0(key,"_active")]] <- in_group & g$epi_ac
      sets[[paste0(key,"_active_gain")]] <- in_group & g$epi_ac & g$ub_gain
    }
  }
  sets
}
markers <- c("e_me3_c","e_me3_m","e_me3_d","me3_c","me3_m","me3_d","me3_ld","ac_c","ac_d",
  "ub_c","ub_d","e_ub_d","e_ac_d","pc_d","k36me2_d","k36me3_d","atac_d","hmc_d","mc_d","sum_d",
  "P7_range","P12_range","P21_range","P21mP7_range","P21mP12_range","P21mP7_L",
  "me3_gain","me3_loss","ub_gain","young_d","young_alt_d","wb_d","te_d")
reported <- c("name","ensembl","chrom","center",labels,"P7_range","P12_range","P21_range","P7_L","P12_L","P21_L",
  "e_me3_d","me3_c","me3_d","me3_m","ac_c","ac_d","ub_d","ub_gain","epi_ac","me3_gain",
  "wb_d","young_d","young_alt_d","te_d","k36me2_d","k36me3_d")
summarize_promoters <- function(g,index) {
  rbindlist(lapply(markers,function(marker) {
    values <- as.numeric(g[[marker]][index])
    y <- values[is.finite(values)]
    data.table(marker,n_total=length(values),n=length(y),positive=sum(y>0),negative=sum(y<0),
        mean=mean(y),median=median(y),p10=quantile(y,.10),p90=quantile(y,.90))
  }))
}
for (scope in c("training","holdout","all")) {
  g <- d[chrom %in% chromosome_set(scope)]
  selection <- groups(g)
  summary <- rbindlist(lapply(selection,function(index) summarize_promoters(g,index)),idcol="group")
  print(summary[group %in% c("wt_me3_Fast","wt_me3_Slow","wt_me3_Up") & marker=="me3_d"])
  write_precise(g[,..reported],file.path(out,paste0("published_gene_",scope,".tsv.gz")))
  write_precise(summary,file.path(out,paste0("published_summary_",scope,".tsv")))
  fwrite(cbind(g[,.(landmark)],as.data.table(selection)),file.path(out,paste0("promoter_groups_",scope,".tsv.gz")),sep="\t")
}
cat("Saved published group summaries in",out,"\n")
