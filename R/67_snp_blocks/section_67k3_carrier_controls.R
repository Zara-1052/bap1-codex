# 67_snp_blocks/section_67k3_carrier_controls.R
# Does expression in the one carrier control follow the mutants or the other controls?
# Unit    A late RNA library and an adult differential gene in the chr8 core.
# Inputs  67g2 dosage, 67b RNA metadata, 67j2 core genes, 10d adult normalized counts.
# Outputs 67_snp_blocks/tables/{rna_carriers,carrier_gene_counts,carrier_control_expression_chr8*}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67k3_carrier_controls.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
location <- Sys.getenv("SNP_RNA","10_rna/tables")
genes <- read.delim(file.path(location,"salmon_adult_adjusted_genes.tsv"))
normalized <- read.delim(file.path(location,"salmon_adult_adjusted_normalized_counts.tsv"))
de <- read.delim(file.path(out,"de_genes_in_interval_adult_core.tsv"))
intervals <- read.delim(file.path(out,"genotype_associated_intervals.tsv"))
core <- subset(intervals,group=="core_span")
stopifnot(nrow(core)==1L,core$chrom=="chr8")
libraries <- subset(read.delim("67_snp_blocks/tables/libraries.tsv"),assay=="RNA")
libraries <- libraries[order(libraries$lib),]
windows <- read.delim(Sys.getenv("SNP_DOSAGE","67_snp_blocks/from_scores/dosage_paths.tsv.gz"))
measured <- readRDS(file.path(out,"library_windows.rds"))
data.table::setDTthreads(1L)

# 1. The RNA check averaged *all* reported dosages, even in windows
# with fewer than ten shared-site reads. Calculate that first and show
# the effect of applying the measurement requirement from 67h as well.
spans <- data.frame(start_mb=c(core$start_mb,44L),end_mb=c(core$end_mb,69L),suffix=c("","_44_69"))
w <- subset(windows,chrom=="chr8" & lib %in% libraries$lib)
calls <- do.call(rbind,lapply(seq_len(nrow(spans)),function(i) {
  lo <- spans$start_mb[i]
  hi <- spans$end_mb[i]
  rows <- subset(w,mb>=lo & mb<hi)
  key <- with(measured$keys,chrom=="chr8" & mb>=lo & mb<hi)
  reliable <- measured$dose[key,libraries$lib,drop=FALSE]
  mean_dose <- tapply(rows$dose,rows$lib,mean)[libraries$lib]
  depth_dose <- colMeans(reliable,na.rm=TRUE)
  data.frame(start_mb=lo,end_mb=hi,libraries[c("lib","run_accession","genotype")],
    windows=as.integer(table(rows$lib)[libraries$lib]),mean_dose,
    measured=colSums(!is.na(reliable)),depth_dose,carrier=mean_dose>=.5,depth_carrier=depth_dose>=.5)
}))
print(calls)
stopifnot(!anyNA(calls$mean_dose))
write_precise(calls,file.path(out,"rna_carriers.tsv"))

# 2. The extended analysis changed the ancestry span only. Both runs
# used the same genes whose midpoints lie in the narrower interval.
# Preserve the first symbol assignment and check it against the BED locus.
g <- match(de$gene_symbol,genes$gene_symbol)
genes_found <- genes[g,c("gene_id","gene_symbol","chrom","start","end")]
genes_found$matches <- as.integer(table(genes$gene_symbol)[de$gene_symbol])
print(genes_found)
stopifnot(!anyNA(g),all(de$start==genes_found$start),all(de$end==genes_found$end))
j <- match(genes_found$gene_id,normalized$gene_id)
stopifnot(!anyNA(j),!anyDuplicated(normalized$gene_id),all(libraries$run_accession %in% names(normalized)))
values <- as.matrix(normalized[j,libraries$run_accession,drop=FALSE])
dimnames(values) <- list(genes_found$gene_symbol,libraries$lib)
counts <- data.frame(genes_found,values)
write_precise(counts,file.path(out,"carrier_gene_counts.tsv"))
print(values["Galnt7",])

# 3. This is a ratio of means of size-factor normalized counts.
# The DESeq2 design adjusted the genotype coefficient for sex and age.
# Those covariates have not been regressed out of these individual counts.
expression_by_carrier <- function(group) {
  regular <- with(group,lib[genotype=="ctrl" & !carrier])
  linked <- with(group,lib[genotype=="ctrl" & carrier])
  mutants <- with(group,lib[genotype=="mut"])
  baseline <- values[,regular,drop=FALSE]
  control <- rowMeans(baseline)
  average <- rowMeans(values[,linked,drop=FALSE])
  mutant <- rowMeans(values[,mutants,drop=FALSE])
  labels <- apply(values[,linked,drop=FALSE],1,function(x)
    paste(sprintf("%s:%.1f",linked,x),collapse=";"))
  data.frame(gene=rownames(values),mean_noncarrier_ctrl=control,carrier_ctrl=unname(labels),
    carrier_ctrl_over_noncarrier_log2=log2(average/control),
    mut_over_noncarrier_ctrl_log2=log2(mutant/control),
    noncarrier_ctrl_range=apply(baseline,1,function(x) sprintf("%.1f-%.1f",min(x),max(x))))
}
for (i in seq_len(nrow(spans))) {
  group <- calls[calls$start_mb==spans$start_mb[i],]
  contrast <- expression_by_carrier(group)
  print(contrast)
  write_precise(contrast,file.path(out,paste0("carrier_control_expression_chr8",spans$suffix[i],".tsv")))
}
cat("The carrier-control comparison is descriptive. Its one animal also carries Cre. Saved to",out,"\n")
