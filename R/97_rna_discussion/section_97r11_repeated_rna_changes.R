# 97_rna_discussion/section_97r11_repeated_rna_changes.R
# Are signed RNA changes larger across distinct adult groups?
# Unit    A gene's product of mutant-control differences in two separate strata.
# Inputs  11f per-stratum changes and 10f eligibility, 95lr04 direct age interactions.
# Outputs 97_rna_discussion/tables/rna_{pair_products,recurring,interactions}.tsv
#         and rna_product_genes.tsv.gz for tracing individual contributions.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r11_repeated_rna_changes.R

source("shared/precision.R")
input <- "11_workbooks/tables"
out <- "97_rna_discussion/tables"
groups <- read.delim(file.path(input,"strata.tsv"))
family <- read.delim("10_rna/equal_samples/common_counts.tsv")
annotation <- read.delim("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv")
early <- groups$group[groups$used & groups$stage=="p12"]
adult <- groups$group[groups$used & groups$stage=="adult"]
sources <- c("DESeq","workbook")

# 1. A P11 female stratum lacks a control. The other three early and
# five adult strata supply distinct animals to each within-age product.
print(groups[!groups$used,])
print(groups[groups$used,])
stopifnot(length(early)==3L,length(adult)==5L)
early_pairs <- combn(early,2L)
adult_pairs <- combn(adult,2L)
pairs <- cbind(early_pairs,adult_pairs)
stages <- c(rep("p12",ncol(early_pairs)),rep("adult",ncol(adult_pairs)))

# 2. Compute products before averaging over genes. Positive products
# reflect concordant directions. Squaring an estimate instead would
# allow its own measurement error to contribute positively every time.
pair_table <- contribution <- intervals <- list()
for (source_name in sources) {
  x <- read.delim(file.path(input,paste0("stratum_changes_",source_name,".tsv")))
  keep <- x$available & x$gene_id %in% family$gene_id
  y <- as.matrix(x[keep,c(early,adult)])
  ids <- x$gene_id[keep]
  chrom <- annotation$chrom[match(ids,annotation$gene_id)]
  stopifnot(!anyNA(chrom),!anyDuplicated(ids),all(is.finite(y)))
  products <- y[,pairs[1,]]*y[,pairs[2,]]
  early_product <- rowMeans(products[,stages=="p12",drop=FALSE])
  adult_product <- rowMeans(products[,stages=="adult",drop=FALSE])
  per_gene <- data.frame(source=source_name,gene_id=ids,chrom,early_product,adult_product,
                         difference=adult_product-early_product)
  contribution[[source_name]] <- per_gene
  pair_table[[source_name]] <- data.frame(source=source_name,stage=stages,n=length(ids),
             left=pairs[1,],right=pairs[2,],product=colMeans(products),row.names=NULL)
  print(head(per_gene))

  # 3. A shared chromosome omission preserves dependence between the
  # ages. The interval describes genomic variation at fixed preparations.
  values <- per_gene[c("early_product","adult_product","difference")]
  center <- colMeans(values)
  omitted <- vapply(paste0("chr",1:19),function(chr) colMeans(values[chrom!=chr,]),numeric(3))
  half <- qt(.975,18)*sqrt(18/19*rowSums((omitted-rowMeans(omitted))^2))
  intervals[[source_name]] <- data.frame(source=source_name,n=length(ids),
    metric=c("p12_cross","adult_cross","diff"),mean=center,genome_lo=center-half,
    genome_hi=center+half,row.names=NULL)
}
summary <- do.call(rbind,intervals)
print(summary)
write_precise(do.call(rbind,contribution),file.path(out,"rna_product_genes.tsv.gz"))
write_precise(do.call(rbind,pair_table),file.path(out,"rna_pair_products.tsv"))
write_precise(summary,file.path(out,"rna_recurring.tsv"))

# 4. A question about a particular gene requires the direct age
# interaction. Compare effect magnitudes only after this separate test.
hits <- read.delim("95_lab_review/tables/interaction_hits.tsv")
tests <- read.delim("10_rna/tables/salmon_joint_adjusted_genotype_age_interaction.tsv")
stopifnot(setequal(hits$gene_id,tests$gene_id[which(tests$padj<.05)]))
comparison <- data.frame(modeled=sum(tests$in_model),tested=sum(is.finite(tests$padj)),called=nrow(hits),
      larger_adult=sum(abs(hits$adult)>abs(hits$young)),larger_early=sum(abs(hits$young)>abs(hits$adult)),
      opposite=sum(hits$adult*hits$young<0))
print(comparison)
write_precise(comparison,file.path(out,"rna_interactions.tsv"))
cat("Saved the age-group products and gene-level interaction counts in",out,"\n")
