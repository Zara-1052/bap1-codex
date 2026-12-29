# 67_snp_blocks/section_67m2_flanking_alleles.R
# Which libraries support a B6N-like allele on either side of Bap1?
# Unit    An observed base at one of the seven retained chr14 sites, with two counting methods.
# Inputs  67e base calls, 67e2 samtools pileups and 67b library labels.
# Outputs 67_snp_blocks/tables/{bap1_base_evidence,bap1_flanks,b6n_nearby_counts,b6n_pooled,
#         b6n_local_library,b6n_local_bins,b6n_local_totals}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67m2_flanking_alleles.R

source("shared/precision.R")
source("67_snp_blocks/b6n_private_sites.R")
out <- "67_snp_blocks/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
reads <- read.delim(file.path(out,"retained_bases.tsv"))
pile <- read.delim(file.path(out,"position_pileups.tsv"))
data.table::setDTthreads(1L)

# 1. None of these seven SNPs was selected independently of the old
# panel. Look at the nucleotide support before equating a difference
# from mm10 with the panel's ALT. In one region only REF was seen.
alphabet <- c("A","C","G","T")
support <- aggregate(cbind(A,C,G,T)~pos1+ref_base,reads,sum)
support$alternate_seen <- vapply(seq_len(nrow(support)),function(i) {
  x <- alphabet[unlist(support[i,alphabet])>0]
  paste(setdiff(x,support$ref_base[i]),collapse=",")
},character(1))
print(support)
if (any(grepl(",",support$alternate_seen))) stop("Multiple non-reference bases at ",support$pos1[grepl(",",support$alternate_seen)][1])
write_precise(support,file.path(out,"bap1_base_evidence.tsv"))

# 2. Recreate the observed-position file and separate the narrower
# five-site neighborhood. Original positions are 1-based. Preserve
# the strict inequality at 35,000,000 used in both reviewers' prose.
positive <- subset(reads,ref+non_reference>0,select=c(lib,genotype,pos1,ref,non_reference))
write_precise(positive,file.path(out,"b6n_nearby_counts.tsv"))
pooled <- aggregate(cbind(non_reference,ref)~pos1+genotype,reads,sum)
print(pooled)
write_precise(pooled,file.path(out,"b6n_pooled.tsv"))
compare <- rbind(data.frame(method="alignment keys",positive),
  data.frame(method="mpileup",subset(pile,ref+non_reference>0,select=names(positive))))
focus <- subset(compare,pos1>28000000L & pos1<35000000L)
by_lib <- aggregate(cbind(non_reference,ref)~method+genotype+lib,focus,sum)
by_lib$all_nonref <- by_lib$ref==0L
by_lib$total <- by_lib$ref+by_lib$non_reference
totals <- aggregate(cbind(non_reference,ref,total,all_nonref)~method+genotype,by_lib,sum)
totals$libraries <- aggregate(total~method+genotype,by_lib,length)$total
print(totals)
print(subset(by_lib,ref>0 & genotype!="wt_development"))
write_precise(by_lib,file.path(out,"bap1_flanks.tsv"))
write_precise(totals,file.path(out,"b6n_local_totals.tsv"))

# 3. Exercise the original depth cap on the observed positions alone.
# An exact zero when there are no reads is only a storage convention.
# Preserve it for comparison and expose the absence of evidence.
sampled <- lapply(seq_len(nrow(libraries)),function(i) {
  x <- subset(reads,lib==libraries$lib[i])
  d <- data.frame(chrom=x$chrom,pos0=x$pos1-1L,ref=x$ref,alt=x$non_reference)
  summarize_b6n(d,libraries[i,])
})
library <- do.call(rbind,lapply(sampled,"[[","library"))
bins <- do.call(rbind,lapply(sampled,"[[","bins"))
library$measured_alt_frac <- ifelse(library$reads>0,library$alt_frac,NA_real_)
print(table(library$genotype,library$reads==0))
write_precise(library,file.path(out,"b6n_local_library.tsv"))
write_precise(bins,file.path(out,"b6n_local_bins.tsv"))
cat("Saved the seven-position evidence and both five-position comparisons in",out,"\n")
