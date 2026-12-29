# 29_k36/section_29k10_gene_and_site_profiles.R
# Do co-located gene-body and summit measurements support the same K36 association?
# Unit    a clean coding gene and each available previously nominated K36 site
# Inputs  29k08 old profile, 29k09 measurements, 29b1–b2 gene bodies, 10e adult RNA and 11 adult workbook
# Outputs 29_k36/tables/legacy/ three aligned gene-site panels, memberships and denominators
# From research/R in mariner_env run
# Rscript 29_k36/section_29k10_gene_and_site_profiles.R

library(data.table)
setDTthreads(1L)
source("29_k36/colocated_signals.R")
source("29_reference/reference_alignment.R")
out <- "29_k36/tables/legacy"
earlier <- read_genes(file.path(out,"old_profile.tsv.gz"))
setnames(earlier,c("gene","start","end"),c("name","old_start","old_end"))
measured <- readRDS(file.path(out,"assigned.rds"))
adjusted <- te_by_id()
wb <- unique_symbols(read_genes(file.path(book_root,"adult_genes.tsv")))
raw_genes <- as.data.table(read_panel("genes","body"))

# 29k10.1  Keep direct gene-name matches and exact locus matches distinct ----
# Earlier intervals used the numerical gene end one base before
# the current half-open end. A symbol-only match is insufficient.
gene_panel <- function(scope) {
  g <- landmark_set("genes","body",scope,eligible_only=FALSE)
  d <- g[clean & !ambiguous_symbol]
  d[,bp:=end-start]
  stopifnot(!anyDuplicated(d$name),!anyDuplicated(earlier$name))
  x <- merge(d,earlier,by="name",all.x=TRUE,sort=FALSE)
  stopifnot(identical(x$landmark,d$landmark))
  x[,same:=!is.na(chr) & chr==chrom & old_start==start & old_end==end-1L]
  cat(scope,nrow(x),"genes,",sum(!is.na(x$chr)),"name matches,",sum(x$same),"same intervals\n")
  # Ranks depend on the current chromosome set. Average each new
  # measure after selecting the same training or holdout genes.
  regions <- raw_genes[match(x$row,row)]
  signal <- same_interval(regions)
  for (field in names(signal)) {
    if (field %in% names(x)) stopifnot(all(float32(signal[[field]])==x[[field]]))
    else x[,(field):=signal[[field]]]
  }
  # RNA measures are joined via unversioned Ensembl for the
  # exon-count model and via unique symbols for the workbook.
  j <- match(x$ensembl,adjusted$gene_id_unversioned)
  x[,c("RNA","expression","rna_fdr"):=list(adjusted$log2FoldChange[j],adjusted$baseMean[j],adjusted$padj[j])]
  i <- match(x$name,wb$gene_symbol)
  x[,c("workbook_RNA","workbook_mean","workbook_fdr"):=list(wb$log2FoldChange[i],wb$baseMean[i],wb$padj[i])]
  for (tag in c("me2","me3")) {
    reference <- measured[anchor==tag & clean & chrom %in% chromosome_set(scope)]
    stopifnot(!anyDuplicated(reference$old_gene))
    fields <- c("k36me2_d","k36me2_all_d","k36me3_d","me3_d","mc_d","hmc_d","sum_d")
    prefix <- if (tag=="me2") "site2_" else "site3_"
    rows <- match(x$name,reference$old_gene)
    x[,(paste0(prefix,fields)):=reference[rows,fields,with=FALSE]]
  }
  x
}

# 29k10.2  Preserve all thirteen overlapping eligibility rules ----
# For a complete gene require at least ten CpGs measured in all
# samples and a link to the historical evoC annotation. The earlier
# paired-peak tests impose their own requirements independently.
gene_groups <- function(x) {
  selected <- !is.na(x$me2_fold) & x$same
  both <- selected & !is.na(x$me3_fold)
  full <- x$ncg>=10L & x$in_evoC
  active <- is.finite(x$expression) & x$expression>=100
  long <- active & x$bp>=10000L
  data.table(all_coding=x$clean,same_genes=x$same,old_me2=selected,old_both=both,
    complete_regions=full,low_rna=full & is.finite(x$expression) & x$expression<10,
    intermediate_rna=full & is.finite(x$expression) & x$expression>=10 & x$expression<=99.999999,
    active=full & active,isolated_active=full & active & !x$overlapping_gene,
    long_active=full & long,long_active_isolated=full & long & !x$overlapping_gene,
    old_both_active=both & active,old_both_in_body=both & x$me2_inside & x$me3_inside)
}
for (scope in c("training","holdout","all")) {
  d <- gene_panel(scope)
  members <- gene_groups(d)
  stopifnot(!anyNA(members))
  summary <- rbindlist(lapply(members,function(take) {
    d[take,.(n=.N,n_rna=sum(is.finite(RNA)),n_commonCG=sum(ncg>0L),
             median_bp=median(bp),median_expression=median(expression,na.rm=TRUE),median_cg=median(ncg))]
  }),idcol="subset")
  print(summary)
  fwrite(cbind(d[,.(name,ensembl)],members),file.path(out,paste0("gene_members_",scope,".tsv.gz")),sep="\t")
  write_precise(summary,file.path(out,paste0("gene_units_",scope,"_n.tsv")))
  # Preserve only the columns required for the subsequent pairwise
  # comparisons and audit. Individual raw measurements remain in 03b.
  fields <- c("chrom","start","end","name","ensembl","same","expression","bp","ncg","overlapping_gene",
      "in_evoC","rna_fdr","k36me2_d","k36me3_d","ub_d","ac_d","me3_d","atac_d","RNA","mc_d","hmc_d",
      "sum_d","share_d","k36me2_ratio","k36me3_ratio","k36me2_rank","k36me3_rank","k36me2_all_d",
      "workbook_RNA","mc_diff","hmc_diff","me2_fold","me3_fold","k27me3_fold","site2_k36me2_all_d",
      "site3_k36me3_d","site2_k36me2_d","site2_k36me3_d","site3_k36me2_d","site2_me3_d","site3_me3_d",
      "site2_mc_d","site2_hmc_d","site2_sum_d")
  saveRDS(list(genes=d[,..fields],groups=members),file.path(out,paste0("gene_units_",scope,".rds")))
}
cat("Saved gene and same-site measurements under",out,"\n")
