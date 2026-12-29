# 97_rna_discussion/section_97r08_tet_estimates.R
# Do the adult RNA data support a coordinated decrease in Tet expression?
# Unit    One vM10 gene. The transcript-level entries are aggregated in 10d.
# Inputs  10a biology, 10b quantified transcript names, 10d adjusted gene estimates
#         on retained and freshly quantified counts, 11a workbook exports.
# Outputs 97_rna_discussion/tables/tet_{genes,transcripts,age,refits,strata}.tsv.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r08_tet_estimates.R

source("shared/precision.R")
input <- "10_rna/tables"
repeated <- "10_rna/requantified/models"
workbooks <- "11_workbooks/tables"
out <- "97_rna_discussion/tables"
genes <- c("Tet1","Tet2","Tet3","Dnmt1")
cutoff <- .05
samples <- read.delim(file.path(input,"public_rnaseq_biology.tsv"))
adult <- samples[samples$stage=="adult",]
adult$stratum <- with(adult,interaction(factor(age_days),factor(sex),birth_date,collection_date,drop=TRUE))
model <- read.delim(file.path(input,"salmon_adult_adjusted_design.tsv"),check.names=FALSE)
design <- model.matrix(~stratum+condition,adult)
stopifnot(identical(adult$accession,model$accession),all(design==as.matrix(model[-1])),
          identical(colnames(design),names(model)[-1]),!anyDuplicated(adult$biosample))
print(table(adult$stratum,adult$condition))
print(range(adult$age_days))
write_precise(adult,file.path(out,"tet_strata.tsv"))

# 1. The slide used the heading "Transcript". Check how many actual
# transcript IDs entered the gene rows. Start from the exact versioned
# assignment and show every gene-to-transcript link separately.
annotation <- read.delim(file.path(input,"gencode_vM10_transcript_gene.tsv"))
links <- annotation[annotation$gene_symbol %in% genes,]
target <- unique(links[c("gene_id","gene_symbol")])
stopifnot(setequal(target$gene_symbol,genes),!anyDuplicated(target$gene_symbol))
target <- target[match(genes,target$gene_symbol),]
index <- data.table::fread(file.path("10_rna/quantified",adult$accession[1],"quant.sf"),
                           select="Name",nThread=1L)$Name
links$in_index <- links$transcript_id %in% index
print(table(links$gene_symbol,links$in_index))
write_precise(links,file.path(out,"tet_transcripts.tsv"))

# 2. The workbook supplies its own family of adjusted probabilities.
# Recover that family on the visible rows before selecting the candidates.
# Dnmt1 is absent from the sheet. Its refit remains informative.
book <- read.delim(file.path(workbooks,"adult_genes.tsv"))
key <- match(target$gene_id,book$gencode_vM10_gene_id_from_symbol)
unmatched <- target[is.na(key),]
print(unmatched)
stopifnot(!anyDuplicated(book$gene_symbol),all(is.finite(book$padj)),
          all(book$gene_symbol[key[!is.na(key)]]==target$gene_symbol[!is.na(key)]))
q <- p.adjust(book$pvalue,method="BH")
stopifnot(max(abs(q-book$padj))<1e-12)
comparison <- data.frame(target,transcripts=vapply(target$gene_id,function(id)
       sum(links$gene_id==id & links$in_index),0L),workbook_lfc=book$log2FoldChange[key],
       workbook_p=book$pvalue[key],workbook_q=book$padj[key],
       workbook_family=nrow(book),row.names=NULL)

# 3. These are per-gene Wald intervals for mutant minus control, in
# log2 units. Apply BH only within each fit's independently filtered
# family. Keep the exact retained estimates and fresh Salmon fit apart.
target_estimates <- function(directory,stage,route) {
  x <- read.delim(file.path(directory,paste0("salmon_",stage,"_adjusted_genes.tsv")))
  j <- match(target$gene_id,x$gene_id)
  accepted <- is.finite(x$padj)
  q <- p.adjust(x$pvalue[accepted],"BH")
  stopifnot(!anyNA(j),!anyDuplicated(x$gene_id),all(x$gene_symbol[j]==target$gene_symbol),
            max(abs(q-x$padj[accepted]))<1e-12)
  chosen <- x[j,]
  width <- qnorm(.975)*chosen$lfcSE
  data.frame(target,stage,route,family=sum(accepted),lfc=chosen$log2FoldChange,
             se=chosen$lfcSE,lo=chosen$log2FoldChange-width,hi=chosen$log2FoldChange+width,
             q=chosen$padj,called=chosen$padj<cutoff,row.names=NULL)
}
retained <- target_estimates(input,"adult","retained")
fresh <- target_estimates(repeated,"adult","fresh")
early <- target_estimates(input,"p12","retained")
fits <- rbind(early,retained,fresh)
comparison$refit_lfc <- retained$lfc
comparison$refit_lo <- retained$lo
comparison$refit_hi <- retained$hi
comparison$refit_q <- retained$q
comparison$includes_zero <- retained$lo<=0 & retained$hi>=0
comparison$fresh_minus_retained <- fresh$lfc-retained$lfc
print(comparison)
print(subset(fits,gene_symbol=="Dnmt1"))
write_precise(comparison,file.path(out,"tet_genes.tsv"))
write_precise(fits,file.path(out,"tet_refits.tsv"))

# 4. An age comparison in controls has a different numerator and
# denominator. A pooled workbook base mean combines genotypes and
# does not estimate either of the two genotype contrasts.
young <- read.delim(file.path(workbooks,"p12_tads_genes.tsv"))
age <- read.delim(file.path(workbooks,"young_vs_adult_ctrl_genes.tsv"))
j <- match(target$gene_id,young$gencode_vM10_gene_id_from_symbol)
k <- match(target$gene_id,age$gencode_vM10_gene_id_from_symbol)
age_contrast <- data.frame(target,workbook_mean_early=young$baseMean[j],workbook_mean_adult=book$baseMean[key],
   young_vs_adult_ctrl=age$log2FoldChange[k],age_q=age$padj[k],adult_mut_vs_ctrl=retained$lfc)
print(age_contrast)
write_precise(age_contrast,file.path(out,"tet_age.tsv"))
cat("Saved annotated candidate intervals and two age questions in",out,"\n")
