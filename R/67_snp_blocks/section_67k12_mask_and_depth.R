# 67_snp_blocks/section_67k12_mask_and_depth.R
# Could masking lab-N positions or counting distinct reads change the allelic-balance claim?
# Unit    A reported gene and span, with one or several RNA observations per alignment.
# Inputs  67k7 inferred allele totals, 67k9 DNA-compatible subsets, 67k11 alignment support.
# Outputs 67_snp_blocks/tables/ase_{conditional_members,observation_units,mask_bounds}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67k12_mask_and_depth.R

source("shared/precision.R")
out <- "67_snp_blocks/tables"
summary <- "67_snp_blocks/alleles_from_summary"
sites <- read.delim(file.path(out,"ase_masked_sites.tsv"))
observations <- read.delim(file.path(out,"ase_alignment_sites.tsv"))
subsets <- read.delim(file.path(out,"ase_dna_subsets.tsv"))
numerators <- read.delim(file.path(summary,"integer_solutions.tsv"))
spans <- read.delim(file.path(summary,"ase_span.tsv"))
data.table::setDTthreads(1L)

# 1. The original site catalog was not kept. At Ints10, three site
# choices give identical DNA depth and ratio. Condition on the RNA
# depth in addition to these DNA constraints before identifying the
# candidate observations. Every conclusion below is conditional.
key <- c("gene","start_mb")
retained <- merge(subset(subsets,compatible),subset(numerators,gene!="all",select=c(gene,start_mb,reads)),
                  by=key)
compatible <- subset(retained,rna_reads==reads)
stopifnot(!anyDuplicated(compatible[key]),nrow(compatible)==sum(numerators$gene!="all"))
members <- do.call(rbind,lapply(seq_len(nrow(compatible)),function(i) {
  d <- compatible[i,]
  where <- as.integer(strsplit(d$sites,",",fixed=TRUE)[[1]])
  data.frame(start_mb=d$start_mb,gene=d$gene,sites[match(where,sites$pos0),])
}))
print(table(members$masked_N,useNA="always"))
stopifnot(!anyNA(members$masked_N),!any(members$masked_N))
write_precise(members,file.path(out,"ase_conditional_members.tsv"))

# 2. An alignment can cover more than one variant. Count it once
# only if the direction (REF or ALT) agrees across observations.
# Count a paired template the same way, excluding mixed assignments.
# These are descriptive sensitivities because the corresponding
# whole-span denominator cannot be recovered from the released data.
collapse_calls <- function(d,by) {
  size <- aggregate(alt~lib+unit,data.frame(d,unit=d[[by]]),length)
  alt <- aggregate(alt~lib+unit,data.frame(d,unit=d[[by]]),sum)
  stopifnot(identical(size[1:2],alt[1:2]))
  data.frame(units=nrow(size),reference=sum(alt$alt==0),alternate=sum(alt$alt==size$alt),
    mixed=sum(alt$alt>0 & alt$alt<size$alt))
}
counts <- do.call(rbind,lapply(seq_len(nrow(compatible)),function(i) {
  g <- compatible[i,]
  at <- members$pos0[members$gene==g$gene & members$start_mb==g$start_mb]
  d <- observations[observations$pos0 %in% at,]
  stopifnot(nrow(d)==g$rna_reads)
  raw <- data.frame(units=nrow(d),reference=sum(!d$alt),alternate=sum(d$alt),mixed=0L)
  same <- rbind(raw,collapse_calls(d,"alignment"),collapse_calls(d,"template"))
  data.frame(gene=g$gene,start_mb=g$start_mb,unit=c("site_observation","alignment","template"),same,
    count=same$reference+same$alternate,fraction=same$alternate/(same$reference+same$alternate),
    meets_depth=same$reference+same$alternate>=20L)
}))
print(subset(counts,!meets_depth))
print(subset(counts,gene %in% c("Tll1","Gpm6a","Cpe","Dctd")))
write_precise(counts,file.path(out,"ase_observation_units.tsv"))

# 3. The study's general method excluded lab-N sites. ase_check.py
# retained them if they passed the other filters. None can change
# a reported gene directly. Removing them can change the span mean.
# Bound that effect by trying every possible lost count between zero
# and the full set of eligible masked RNA observations, all REF here.
masked <- subset(observations,masked_N)
stopifnot(!any(masked$alt))
tests <- do.call(rbind,lapply(seq_len(nrow(spans)),function(i) {
  span <- spans[i,]
  loss <- sum(masked$pos0>=span$start_mb*1e6 & masked$pos0<span$end_mb*1e6)
  d <- subset(numerators,gene!="all" & start_mb==span$start_mb)
  do.call(rbind,lapply(0:loss,function(lost) {
    p0 <- span$rna_alt/(span$rna_reads-lost)
    p <- mapply(function(x,n) stats::binom.test(x,n,p=p0)$p.value,d$alt,d$reads)
    data.frame(gene=d$gene,start_mb=span$start_mb,masked_ref_lost=lost,p0,p,
               nominal=p<.05,q=p.adjust(p,"BH"))
  }))
}))
print(with(tests,table(start_mb,masked_ref_lost,nominal)))
write_precise(tests,file.path(out,"ase_mask_bounds.tsv"))
cat("The range bounds possible losses and need not be attainable at every count. Saved in",out,"\n")
