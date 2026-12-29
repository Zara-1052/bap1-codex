# 10_rna/historical/section_10h_adult_import.R
# If adult samples alone determine effective lengths, how do their fits change?
# Unit    One vM10 gene in a model of 14 adult libraries.
# Inputs  10a labels and transcript map, retained Salmon quant.sf files.
# Outputs 10_rna/historical/adult_import/salmon_adult_* import matrices,
#         two designs, two sets of normalized counts and two gene tables.
# From research/R in cleave run   Rscript 10_rna/historical/section_10h_adult_import.R
#
# The earlier printed program accepted an adult-only import. Its parse
# record does not show execution. The published adult results in 10d
# follow the joint import. Leave both versions intact.

suppressPackageStartupMessages({
  library(DESeq2)
  library(tximport)
})
input <- "10_rna/tables"
out <- "10_rna/historical/adult_import"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
salmon <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/rna/public_salmon")
genes <- read.delim(file.path(input,"gencode_vM10_genes_bed_coordinates.tsv"))
mapping <- read.delim(file.path(input,"gencode_vM10_transcript_gene.tsv"))
samples <- read.delim(file.path(input,"public_rnaseq_biology.tsv"))
minimum <- 10L
options(readr.num_threads=1L)
save_table <- function(d,label) {
  path <- file.path(out,paste0("salmon_adult_",label,".tsv"))
  write.table(d,path,quote=FALSE,sep="\t",row.names=FALSE,na="NA")
  cat(nrow(d),"rows in",path,"\n")
}
save_matrix <- function(x,label)
  save_table(data.frame(gene_id=rownames(x),x,check.names=FALSE),label)

# 1. Subset before creating the sex and age strata and before import.
# Inspect a missing transcript name before attempting gene aggregation.
adult <- subset(samples,stage=="adult")
rownames(adult) <- adult$accession
adult$condition <- factor(adult$condition,levels=c("ctrl","mut"))
adult$sex <- factor(adult$sex)
adult$age <- factor(adult$age_days)
adult$stratum <- with(adult,interaction(age,sex,birth_date,collection_date,drop=TRUE))
print(with(adult,table(stratum,condition)))
files <- setNames(file.path(salmon,adult$accession,"quant.sf"),adult$accession)
stopifnot(all(table(adult$condition)==7L),!anyDuplicated(adult$biosample),
          all(file.exists(files)),!anyDuplicated(mapping$transcript_id))
index <- data.table::fread(files[1],select="Name",nThread=1L)$Name
extra <- setdiff(index,mapping$transcript_id)
if (length(extra)) stop("Unmapped transcript ",extra[1])
for (file in files) {
  ids <- data.table::fread(file,select="Name",nThread=1L)$Name
  if (!identical(index,ids)) stop("Inspect transcript index for ",file)
}

# 2. tximport supplies the length offsets. A gene with zero abundance
# in one library can acquire an imputed length from the other libraries.
counts_by_gene <- tximport(files,type="salmon",tx2gene=mapping[c("transcript_id","gene_id")],
                           countsFromAbundance="no")
stopifnot(identical(colnames(counts_by_gene$counts),adult$accession))
save_matrix(counts_by_gene$counts,"estimated_gene_fragments")
save_matrix(counts_by_gene$abundance,"gene_tpm")
save_matrix(counts_by_gene$length,"gene_effective_lengths")

# 3. Reapply the same count and independent filtering rules. Keep
# every annotated row including untested and unquantifiable genes.
estimate <- function(formula,label) {
  design <- model.matrix(formula,adult)
  stopifnot(qr(design)$rank==ncol(design))
  save_table(data.frame(accession=adult$accession,design,check.names=FALSE),paste0(label,"_design"))
  d <- DESeqDataSetFromTximport(counts_by_gene,adult,formula)
  measured <- rowSums(counts(d))>=minimum
  cat(sum(measured),"eligible genes in",label,"\n")
  fit <- DESeq(d[measured,])
  save_matrix(counts(fit,normalized=TRUE),paste0(label,"_normalized_counts"))
  result <- as.data.frame(results(fit,contrast=c("condition","mut","ctrl")))
  matched <- result[match(genes$gene_id,rownames(result)),]
  rownames(matched) <- rownames(genes)
  matched$ci95_low_log2 <- matched$log2FoldChange-qnorm(.975)*matched$lfcSE
  matched$ci95_high_log2 <- matched$log2FoldChange+qnorm(.975)*matched$lfcSE
  matched$gene_in_transcript_index <- genes$gene_id %in% rownames(counts_by_gene$counts)
  matched$in_model <- genes$gene_id %in% rownames(result)
  output <- cbind(genes,matched)
  save_table(output,paste0(label,"_genes"))
  output
}
adjusted <- estimate(~stratum+condition,"adjusted")
print(adjusted[adjusted$gene_symbol=="Dnmt1",c("gene_id","log2FoldChange","lfcSE","padj")])
unadjusted <- estimate(~condition,"unadjusted")
sessionInfo()
