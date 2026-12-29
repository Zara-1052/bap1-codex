# 67_snp_blocks/section_67k9_predict_rna.R
# How much of the mutant RNA depth is forced by the reported DNA measurements alone?
# Unit    A subset of the independently measured DNA candidates within one reported gene.
# Inputs  67k4–5 per-site counts, 10d gene loci and reported DNA site counts and fractions.
# Outputs 67_snp_blocks/tables/ase_{dna_subsets,predictions,compatible_sites}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67k9_predict_rna.R

source("shared/precision.R")
out <- "67_snp_blocks/tables"
archive <- "../reviews/opus_audit/snp_blocks/results"
counts <- read.delim(file.path(out,"ase_possible_counts.tsv"))
limits <- subset(read.delim(file.path(out,"ase_limits.tsv")),!repaired)
spans <- data.frame(start_mb=c(49L,44L),end_mb=69L,suffix=c("","_44_69"))
data.table::setDTthreads(1L)

# 1. Keep only the gene identity and DNA constraints. Testing the
# RNA counts requires that none of those counts influence selection.
dna_records <- lapply(seq_len(nrow(spans)),function(i) {
  path <- file.path(archive,paste0("ase_chr8_core",spans$suffix[i],".tsv"))
  d <- read.delim(path)[c("gene","start","end","donor_sites","dna_alt_frac")]
  data.frame(start_mb=spans$start_mb[i],end_mb=spans$end_mb[i],d)
})
dna <- do.call(rbind,dna_records)
keys <- with(limits,paste(start_mb,gene_symbol,start,end))
j <- match(with(dna,paste(start_mb,gene,start,end)),keys)
if (anyNA(j)) stop("Unmatched gene ",dna$gene[which(is.na(j))[1]])
stopifnot(!anyDuplicated(keys),all(dna$donor_sites<=limits$positions[j]))
dna$gene_id <- limits$gene_id[j]
print(dna[c("gene","donor_sites","dna_alt_frac")])

# 2. Enumerate exactly k distinct positions from the independently
# scanned allele candidates. The historical gene interval starts
# one base earlier than the BED annotation, as quantified in 67k2.
# For each possible subset compare the DNA ratio at its stored precision.
possible_subsets <- function(g) {
  s <- subset(counts,start_mb==g$start_mb & pos0>=g$start-1L & pos0<g$end)
  groups <- combn(nrow(s),g$donor_sites,simplify=FALSE)
  combinations <- do.call(rbind,lapply(groups,function(i) {
    y <- s[i,]
    f <- sum(y$dna_alt)/sum(y$dna_ref+y$dna_alt)
    ok <- !anyDuplicated(y$pos0) && as.numeric(sprintf("%.4g",f))==g$dna_alt_frac
    data.frame(sites=paste(y$pos0,collapse=","),dna_ref=sum(y$dna_ref),
      dna_alt=sum(y$dna_alt),fraction=f,compatible=ok,
      rna_reads=sum(y$rna_reads),rna_alt=sum(y$rna_alt))
  }))
  if (!any(combinations$compatible)) stop("No DNA-compatible site subset for ",g$gene)
  fits <- subset(combinations,compatible)
  candidates <- unlist(groups[combinations$compatible])
  n <- tabulate(candidates,nbins=nrow(s))
  site_support <- data.frame(gene=g$gene,s,compatible=n,required=n==nrow(fits))
  predictions <- data.frame(gene=g$gene,start_mb=g$start_mb,choices=nrow(combinations),
    compatible=nrow(fits),required_sites=sum(site_support$required),observed_sites=g$donor_sites,
    low_reads=min(fits$rna_reads),high_reads=max(fits$rna_reads),
    low_alt=min(fits$rna_alt),high_alt=max(fits$rna_alt))
  list(subsets=data.frame(gene=g$gene,start_mb=g$start_mb,combinations),sites=site_support,
       predictions=predictions)
}

# 3. A unique prediction is conditional on the retained DNA totals.
# It does not recover the original strain-specific filters or validate
# a genotype call at a site outside these genes.
example <- possible_subsets(subset(dna,gene=="Tll1" & start_mb==49L))
print(subset(example$subsets,compatible))
sets <- lapply(seq_len(nrow(dna)),function(i) possible_subsets(dna[i,]))
predictions <- do.call(rbind,lapply(sets,"[[","predictions"))
print(predictions)
write_precise(predictions,file.path(out,"ase_predictions.tsv"))
write_precise(do.call(rbind,lapply(sets,"[[","subsets")),file.path(out,"ase_dna_subsets.tsv"))
write_precise(do.call(rbind,lapply(sets,"[[","sites")),file.path(out,"ase_compatible_sites.tsv"))
cat(sum(predictions$compatible==1L),"unique DNA-compatible assignments of",nrow(predictions),"saved to",out,"\n")
