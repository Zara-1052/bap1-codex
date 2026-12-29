# 29_gene_timing/section_29gt14_gene_figure_data.R
# Which RNA libraries and gene responses underlie the four panels?
# Unit    one library, one upper- or lower-quarter gene, a positional effect or a matching contrast
# Inputs  29gt04 RNA fits, 29gt07, 29gt10 and 29gt11 gene summaries
# Outputs 29_gene_timing/tables/ gene_figure panels, explicit group means and adjusted coefficients
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt14_gene_figure_data.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_gene_timing/tables"
meta <- fread("10_rna/tables/public_rnaseq_biology.tsv")
rna <- fread(file.path(out,"timing_gene_rna_samples.tsv"))
fit <- fread(file.path(out,"timing_gene_rna_models.tsv"))
sites <- fread(file.path(out,"gene_illustration.tsv.gz"))
effects <- fread(file.path(out,"gene_cross_location.tsv"))
match_results <- fread(file.path(out,"gene_rematch.tsv"))
markers <- c("me3","ac","ub","atac","z")
comparisons <- c("same_genes","early_RNA","promoter_H3K27","promoter_ac","promoter","body","both")

# 29gt14.1  Keep unadjusted library means and adjusted coefficients apart ----
# Within a genotype, offset each point in order of age, sex and
# accession. The model uses age, sex, birth and collection strata.
a <- rna[contrast=="expressed" & measure=="log_counts_plus_1"]
i <- match(a$sample,meta$accession)
stopifnot(nrow(a)==24L,!anyNA(i),!anyDuplicated(i),!anyDuplicated(a$sample),
          identical(a$stage,meta$stage[i]),identical(a$condition,meta$condition[i]))
a[,c("sex","age_days"):=list(meta$sex[i],meta$age_days[i])]
setorder(a,stage,condition,age_days,sex,sample)
a[,center:=2.45*(stage=="adult")+(condition=="mut")]
a[,x:=center+seq(-.18,.18,length.out=.N),by=.(stage,condition)]
means <- a[,.(n=.N,mean=mean(difference)),by=.(stage,condition,center)]
adjusted <- fit[contrast=="expressed" & measure=="log_counts_plus_1" & age!="adult_minus_early"]
adjusted[,c("x","stage","label"):=list(.5+2.45*(age=="adult"),ifelse(age=="adult","adult","p12"),
                            sprintf("Adjusted Δ %+.2f",estimate))]
print(means)
print(adjusted[,.(stage,estimate,low,high)])

# 29gt14.2  Keep the illustrative K36 split separate from model weights ----
# These 380 points are unweighted. The other two panels use the
# 701 genes with distinct promoter and interior measurements.
b <- sites[quarter %in% c("lower","upper")]
stopifnot(all(b[,.N,by=quarter]$N==190L),all(between(b$local_K27,-.69,2.6)),
          all(between(b$log2_adult_genotype,-2.72,.88)))
positions <- effects[scheme=="projection" & assay %in% markers]
positions[,y:=5L-match(assay,markers)+.218*(2L-match(area,c("local","tss","interior")))]
d <- match_results[measure=="log2_adult_genotype"][match(comparisons,contrast)]
d[,y:=.N-seq_len(.N)]
d[,c("first_label","label"):=list(sprintf("%+.2f",estimate),sprintf("%+.3f",estimate))]
stopifnot(nrow(positions)==15L,nrow(d)==7L,all(is.finite(d$estimate)),all(between(a$difference,-.43,.11)))
print(d[,.(contrast,estimate,chr_low,chr_high)])
tables <- list(libraries=a,means=means,adjusted=adjusted,scatter=b,positions=positions,matching=d)
for (name in names(tables))
  write_precise(tables[[name]],file.path(out,paste0("gene_figure_",name,".tsv")))
cat("Saved",sum(vapply(tables,nrow,1L)),"figure records in",out,"\n")
