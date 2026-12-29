# 29_coding/section_29c19_population_changes.R
# Do whole-gene changes persist in intact spans, long genes, and those absent from the old table?
# Unit    One prespecified population of eligible gene bodies in one histone assay.
# Inputs  29c07 identities and 29c13 full-depth model outputs.
# Outputs 29_coding/tables/ coding_<assay>_subsets.tsv, examples and the membership key.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c19_population_changes.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_comparisons.R")
requested <- strsplit(Sys.getenv("BAP1_POLYCOMB_MARKS","me1,adult,early,normal,ac"),",",fixed=TRUE)[[1]]
genes <- gene_table("me1")
groups <- gene_populations(genes)

# 29c19.1  Distinguish an untested union from an ambiguous assignment ----
# Flags on the earlier v2 analysis enter only when a unique
# reciprocal match exists. A separate comparison looks at genes
# with no overlapping coding span in the first place.
print(table(genes$reported,genes$overlapping_gene,useNA="always"))
print(genes[name %in% loci,.(id,name,ref,reported,gene_bp,retained_bp,expressed,logFC,q)])
stopifnot(!anyNA(unlist(groups)))
write_precise(cbind(genes[,.(id)],as.data.table(groups)),file.path(coding_tables,"membership.tsv.gz"))

# 29c19.2  Keep both the initial and fitted denominators ----
# Count gains and losses only after the original 15-fragment
# condition. RNA correlations require mean expression at least 100
# and coverage in the histone assay.
describe <- function(x,mark,group) {
  observed <- x[is.finite(logFC)]
  u <- observed[expressed==TRUE]
  stopifnot(nrow(observed)>0L)
  rank_cor <- function(field) {
    if (nrow(u)<10L) return(NA_real_)
    cor(u$logFC,u[[field]],method="spearman")
  }
  data.table(mark,group,n=nrow(x),n_tested=nrow(observed),median_gene_bp=median(as.numeric(x$gene_bp)),
    median=median(observed$logFC),mean=mean(observed$logFC),q10=quantile(observed$logFC,.1),
    q90=quantile(observed$logFC,.9),neg=sum(observed$logFC<0),pos=sum(observed$logFC>0),
    up=sum(observed$logFC>0 & observed$q<.05),down=sum(observed$logFC<0 & observed$q<.05),
    above_half=sum(observed$logFC>.5),below_half=sum(observed$logFC< -.5),n_rna=nrow(u),
    rho_adult=rank_cor("adult_lfc"),rho_early=rank_cor("early_lfc"),rho_age=rank_cor("interaction_lfc"))
}
for (assay in requested) {
  folder <- if (assay=="ub") file.path(coding_tables,"extension") else coding_tables
  d <- gene_table(assay)
  stopifnot(identical(d$id,genes$id))
  table <- rbindlist(lapply(names(groups),function(label)describe(d[groups[[label]]],assay,label)))
  print(table[group %in% c("all","long_expressed","long_expressed_absent")])
  write_precise(table,file.path(folder,paste0("coding_",assay,"_subsets.tsv")))
  write_precise(d[name %in% loci],file.path(folder,paste0("coding_",assay,"_examples.tsv")))
}
cat("Saved gene populations, subset estimates and named examples in",coding_tables,"\n")
