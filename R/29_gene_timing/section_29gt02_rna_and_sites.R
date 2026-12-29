# 29_gene_timing/section_29gt02_rna_and_sites.R
# Which gene and RNA measurements belong to the same active H2AK119ub gain?
# Unit    one modeled vM10 gene matched to one vM25 gene and one H2AK119ub summit
# Inputs  29c06 timing candidates, 29d1 measured sites, 29gt01 TRAP CPMs and 10 joint RNA tables
# Outputs 29_gene_timing/tables/ timing_genes.tsv.gz, 24-library design and full gene_measurements.rds
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt02_rna_and_sites.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/timing_models.R")
out <- gene_root
rna <- "10_rna/tables"
selected <- fread("29_coding/tables/timing_candidates.tsv.gz")
sites <- matching_population("all")
reference <- fread(file.path(out,"trap_scores.tsv.gz"))
meta <- as.data.table(tsv_decimal(file.path(rna,"public_rnaseq_biology.tsv")))
counts <- as.data.table(tsv_decimal(file.path(rna,"salmon_joint_unadjusted_normalized_counts.tsv")))

# 29gt02.1  Link the exact chosen summit to its measured and modeled values ----
# Each 4,001 bp interval already fits exactly one coding gene in
# both annotations. The 29c06 transcript identity check precedes
# selection by control acetylation. Keep versioned IDs for RNA.
i <- match(selected$landmark,sites$landmark)
stopifnot(!anyNA(i),!anyDuplicated(i),all(sites$center[i]==selected$center),all(sites$row[i]==selected$row))
d <- sites[i]
fields <- c("ensembl","id10","id25","name","strand","length","pos","lnbp","model","baseMean",
   "expressed",paste0("log2_",rna_terms),paste0("padj_",rna_terms),paste0("se_",rna_terms))
d[,(fields):=selected[,..fields]]
stopifnot(!anyDuplicated(d$ensembl),!anyDuplicated(d$id10),all(d$model))
j <- match(d$ensembl,reference$ensembl)
d[,(trap_groups):=lapply(reference[j,..trap_groups],function(v)log2(1+v))]
show <- c("landmark","chrom","center","ensembl","id10","id25","name","strand","length","pos",
      "model","baseMean","me3_d","k36me2_d","e_me3_d","ub_d","ac_d",trap_groups,
      paste0("log2_",rna_terms),paste0("padj_",rna_terms),paste0("se_",rna_terms))
print(d[,.(genes=.N,normal_matched=sum(!is.na(P7_Math1))),by=expressed])
print(d[is.na(P7_Math1),.(landmark,ensembl,name,expressed)])
write_precise(d[,..show],file.path(out,"timing_genes.tsv.gz"))

# 29gt02.2  Carry the RNA design, normalized counts and fitted effects separately ----
# The adjusted DESeq2 effects and a second fit to a weighted log
# count contrast ask different questions. Match by accession before
# forming a genotype indicator or a sample-level contrast.
stopifnot(nrow(meta)==24L,!anyDuplicated(meta$accession),!anyDuplicated(counts$gene_id),
          setequal(names(counts),c("gene_id",meta$accession)))
k <- match(d$id10,counts$gene_id)
stopifnot(!anyNA(k))
raw <- as.matrix(counts[k,meta$accession,with=FALSE])
rownames(raw) <- d$id10
stopifnot(min(raw)>=0,all(is.finite(raw)))
design <- rna_design(meta)
print(meta[,.(n=.N),by=.(stage,age_days,sex,condition)])
write_precise(cbind(meta[,.(accession,stage,condition)],as.data.table(design)),file.path(out,"rna_design.tsv"))
saveRDS(list(sites=d,counts=raw,meta=meta,design=design),file.path(out,"gene_measurements.rds"))
cat("Saved",nrow(d),"genes and",ncol(raw),"RNA libraries in",out,"\n")
