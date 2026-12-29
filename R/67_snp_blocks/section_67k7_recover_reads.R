# 67_snp_blocks/section_67k7_recover_reads.R
# Do the reported RNA fractions and depths determine unique ALT read counts?
# Unit    A published adult gene or whole span in the chr8 carrier mutants.
# Inputs  Original 4-digit RNA fractions, integer denominators in the archive logs, 10d gene models.
# Outputs 67_snp_blocks/alleles_from_summary/{ase_counts,ase_span,integer_solutions}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67k7_recover_reads.R

source("shared/precision.R")
out <- "67_snp_blocks/alleles_from_summary"
archive <- "../reviews/opus_audit/snp_blocks"
genes <- subset(read.delim("10_rna/tables/salmon_adult_adjusted_genes.tsv"),chrom=="chr8" & in_model)
spans <- data.frame(start_mb=c(49L,44L),end_mb=69L,suffix=c("","_44_69"))
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)

# 1. A four-digit fraction may correspond to several numerators.
# Try every integer and retain evidence of ambiguity. No test P values
# enter this calculation, and a nonunique allocation must stop the fit.
recover_reads <- function(n,f) {
  choices <- 0:n
  rounded <- as.numeric(sprintf("%.4g",choices/n))
  compatible <- choices[rounded==f]
  data.frame(reads=n,displayed=f,solutions=length(compatible),
             alt=if (length(compatible)==1L) compatible else NA_integer_)
}
print(recover_reads(39,.6154))

# 2. Join with symbol *and* both gene coordinates. Donor counts and
# DNA ratios are supplied. The allele-level archive has no DNA depths.
counts <- spans_read <- evidence <- list()
for (i in seq_len(nrow(spans))) {
  lo <- spans$start_mb[i]
  hi <- spans$end_mb[i]
  suffix <- spans$suffix[i]
  path <- file.path(archive,"results",paste0("ase_chr8_core",suffix,".tsv"))
  x <- read.delim(path,na.strings=c("NA",""))
  gene_key <- with(genes,paste(gene_symbol,start,end))
  j <- match(with(x,paste(gene,start,end)),gene_key)
  stopifnot(!anyNA(j),!anyDuplicated(gene_key),!anyDuplicated(j),all(x$rna_reads>=20L))
  log <- readLines(file.path(archive,"logs",paste0("ase_check",suffix,".log")))
  totals <- grep("^span-wide RNA alt fraction",log,value=TRUE)
  n <- as.integer(sub(".*reads ","",totals))
  fraction <- unique(x$span_rna_alt_frac)
  stopifnot(length(n)==1L,length(fraction)==1L)
  trials <- do.call(rbind,Map(recover_reads,c(n,x$rna_reads),c(fraction,x$rna_alt_frac)))
  evidence[[i]] <- data.frame(start_mb=lo,end_mb=hi,gene=c("all",x$gene),trials)
  if (anyNA(trials$alt)) {
    print(subset(evidence[[i]],solutions!=1))
    stop("Ambiguous numerator in ",path)
  }
  spans_read[[i]] <- data.frame(start_mb=lo,end_mb=hi,rna_reads=n,rna_alt=trials$alt[1])
  counts[[i]] <- data.frame(start_mb=lo,end_mb=hi,repaired=FALSE,gene_id=genes$gene_id[j],
    donor_sites=x$donor_sites,rna_reads=x$rna_reads,rna_alt=trials$alt[-1L],dna_alt_frac=x$dna_alt_frac)
}
solutions <- do.call(rbind,evidence)
print(solutions)
write_precise(solutions,file.path(out,"integer_solutions.tsv"))
write_precise(do.call(rbind,counts),file.path(out,"ase_counts.tsv"))
write_precise(do.call(rbind,spans_read),file.path(out,"ase_span.tsv"))
cat("Conditional RNA numerators saved to",out,"\n")
