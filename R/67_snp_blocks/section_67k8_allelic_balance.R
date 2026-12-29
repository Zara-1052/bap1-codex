# 67_snp_blocks/section_67k8_allelic_balance.R
# Does the RNA ALT fraction in one gene differ from the span-wide ALT fraction?
# Unit    A modelled adult gene with at least 20 pooled carrier-mutant RNA reads.
# Inputs  67k7 reconstructed read totals or 67k6 count tables and 10d adult gene statistics.
# Outputs ase_chr8_core*.tsv and allele_decisions.tsv beside the selected input counts.
# From research/R run   Rscript 67_snp_blocks/section_67k8_allelic_balance.R

source("shared/precision.R")
out <- Sys.getenv("ASE_INPUT","67_snp_blocks/alleles_from_summary")
genes <- read.delim("10_rna/tables/salmon_adult_adjusted_genes.tsv")
counts <- read.delim(file.path(out,"ase_counts.tsv"))
spans <- read.delim(file.path(out,"ase_span.tsv"))
stopifnot(!anyDuplicated(genes$gene_id),!anyDuplicated(spans[c("start_mb","end_mb")]))
data.table::setDTthreads(1L)

# 1. The binomial reference is the ALT fraction over all donor sites
# in the span. The gene's own observations also enter that reference.
# The DNA fraction is descriptive and is not the null probability.
allele_test <- function(d,p0) {
  j <- match(d$gene_id,genes$gene_id)
  stopifnot(!anyNA(j),all(genes$in_model[j]),all(d$rna_reads>=20L))
  g <- genes[j,]
  p <- mapply(function(a,n) stats::binom.test(a,n,p=p0,alternative="two.sided")$p.value,
              d$rna_alt,d$rna_reads)
  table <- data.frame(gene=g$gene_symbol,start=g$start,end=g$end,baseMean=g$baseMean,
    log2FC=g$log2FoldChange,padj=g$padj,donor_sites=d$donor_sites,rna_reads=d$rna_reads,
    rna_alt_frac=d$rna_alt/d$rna_reads,dna_alt_frac=d$dna_alt_frac,p_vs_span=p,span_rna_alt_frac=p0)
  table[order(table$padj,table$start,na.last=TRUE),]
}
print(spans)
results <- list()
for (i in seq_len(nrow(spans))) {
  span <- spans[i,]
  p0 <- span$rna_alt/span$rna_reads
  local <- subset(counts,start_mb==span$start_mb & end_mb==span$end_mb)
  for (fix in unique(local$repaired)) {
    d <- subset(local,repaired==fix & rna_reads>=20L)
    tested <- allele_test(d,p0)
    suffix <- if (i==1L) "" else paste0("_",span$start_mb,"_",span$end_mb)
    label <- paste0("ase_chr8_core",suffix,if (fix) "_BED" else "")
    write_precise(tested,file.path(out,paste0(label,".tsv")))
    print(tested)

    # 2. Show nominal results beside an explicit sensitivity to
    # multiplicity within this span. Adult expression BH values in
    # the gene table refer to a different family of hypotheses.
    q <- p.adjust(tested$p_vs_span,method="BH")
    results[[label]] <- data.frame(start_mb=span$start_mb,end_mb=span$end_mb,repaired=fix,
      gene=tested$gene,p=tested$p_vs_span,nominal=tested$p_vs_span<.05,q,within_span=q<.05)
  }
}
decisions <- do.call(rbind,results)
print(subset(decisions,nominal))
write_precise(decisions,file.path(out,"allele_decisions.tsv"))
cat("Saved",nrow(decisions),"gene-by-span tests to",out,"\n")
