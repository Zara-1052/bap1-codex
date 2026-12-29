# 67_snp_blocks/section_67k2_boundary_effect.R
# Can correcting the transcript start change any published allelic RNA comparison?
# Unit    One potential extra nucleotide, gene and adult RNA library.
# Inputs  67k DNA screen, 67b RNA BAMs, original retained tested genes at both interval definitions.
# Outputs 67_snp_blocks/tables/{boundary_rna,boundary_effect}.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67k2_boundary_effect.R

source("shared/precision.R")
source("63_chromatin_identity/bap1_fragments.R")
out <- "67_snp_blocks/tables"
root <- "../reviews/opus_audit/snp_blocks/results"
sites <- read.delim(file.path(out,"boundary_sites.tsv"))
genes <- read.delim(file.path(out,"boundary_genes.tsv"))
rna <- subset(read.delim(file.path(out,"libraries.tsv")),assay=="RNA" & genotype=="mut")
potential <- subset(sites,possible)
relevant <- merge(potential,genes,by.x=c("chrom","pos0"),by.y=c("chrom","extra_zero_based"))
print(relevant)
data.table::setDTthreads(1L)

# 1. The literal test accepted positions >= start - 1, even though
# 10a had already converted starts to BED. Only Aga has sufficient
# DNA support for any candidate allele at the extra base. A change in
# the RNA statistic also requires RNA observations at that base.
records <- do.call(rbind,lapply(seq_len(nrow(relevant)),function(i) {
  d <- relevant[i,]
  do.call(rbind,lapply(seq_len(nrow(rna)),function(j) {
    # Counting even before duplicate and base filters gives an upper
    # bound on affected reads. Restrict the query to one base.
    reads <- scan_interval(rna$bam[j],d$chrom,d$pos0,d$pos0+1L,c("flag","mapq"))
    keep <- bitwAnd(reads$flag,3852L)==0L & bitwAnd(reads$flag,2L)>0L & reads$mapq>=30L
    data.frame(gene_id=d$gene_id,symbol=d$gene_symbol,pos0=d$pos0,library=rna$lib[j],
      overlaps=length(keep),possible_reads=sum(keep))
  }))
}))
print(records)
write_precise(records,file.path(out,"boundary_rna.tsv"))

# 2. Restrict historical and BED-corrected membership separately. A
# potential DNA-only site could alter a published DNA fraction only
# if the corresponding gene passed the RNA read threshold.
pools <- do.call(rbind,lapply(c("","_44_69"),function(suffix) {
  source <- read.delim(file.path(root,paste0("ase_chr8_core",suffix,".tsv")))
  lo <- if (suffix=="") 49000000L else 44000000L
  inside <- relevant$pos0>=lo & relevant$pos0<69000000L
  published <- relevant$gene_symbol %in% source$gene
  data.frame(start=lo,end=69000000L,reported=nrow(source),
    historical_candidates=sum(inside),corrected_candidates=0L,
    possible_extra_DNA_among_reported=sum(inside & published),
    possible_extra_RNA=sum(records$possible_reads[records$pos0>=lo]))
}))
print(pools)
stopifnot(all(pools$possible_extra_DNA_among_reported==0L),all(pools$possible_extra_RNA==0L))
write_precise(pools,file.path(out,"boundary_effect.tsv"))
cat("Neither span can lose a reported RNA observation or alter a reported gene's donor-site count\n")
