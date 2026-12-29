# 67_snp_blocks/section_67j_intervals.R
# Which physical spans follow from the genome-wide animal test?
# Unit    One 1 Mb position, then a continuous run of consecutive positions.
# Inputs  67i carrier tests, assay differences and mm10 GENCODE vM25 gene BED.
# Outputs 67_snp_blocks/tables/{genotype_associated_intervals,cohort_imbalance_runs,genes_in_interval_*}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67j_intervals.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
scan <- read.delim(file.path(out,"window_genotype_tests.tsv.gz"))
cohorts <- read.delim(file.path(out,"cohort_dose_differences.tsv.gz"))
annotation <- Sys.getenv("MGP_GENE_BED","/data2/codex/repos/emseq-repo/data/gencode.vM25.mouse.genes.annotation.bed")
genes <- read.delim(annotation)
data.table::setDTthreads(1L)

# 1. The post hoc core definition describes how strongly a window
# segregates. It did not require a separate family-wise P threshold.
# Merge adjacent passing windows only after sorting by genomic position.
consecutive <- function(x) {
  x <- x[order(x$group,x$chrom,x$mb,method="radix"),]
  breaks <- c(TRUE,diff(x$mb)!=1 | diff(data.table::rleid(x$group,x$chrom))!=0)
  first <- which(breaks)
  last <- c(first[-1L]-1L,nrow(x))
  data.frame(group=x$group[first],chrom=x$chrom[first],start_mb=x$mb[first],
             end_mb=x$mb[last]+1L,n_windows=last-first+1L)
}
significant <- subset(scan,p_carrier_fwer_perm<.05)
significant$group <- "fwer05"
core <- subset(scan,mut_carriers>=.8*n_mut & ctrl_carriers<=2 & n_mut>=10 & n_ctrl>=10)
core$group <- "core"
areas <- consecutive(significant)
parts <- consecutive(core)
# The full span includes gaps and any intervening measured windows
# that failed the post hoc carrier cutoffs. It is a descriptive bound.
span <- do.call(rbind,lapply(split(parts,parts$chrom),function(x) {
  left <- min(x$start_mb)
  right <- max(x$end_mb)
  data.frame(group="core_span",chrom=x$chrom[1],start_mb=left,end_mb=right,n_windows=right-left)
}))
intervals <- rbind(areas,parts,span)
print(intervals)
write_precise(intervals,file.path(out,"genotype_associated_intervals.tsv"))

# 2. Follow the adult control-positive locus through a midpoint lookup.
# The BED label names can repeat. Keep the first record as in the
# original list and retain every duplicated label for inspection.
genes$chrom <- paste0("chr",genes$Chromosome)
repeated <- duplicated(genes$Name) | duplicated(genes$Name,fromLast=TRUE)
write_precise(genes[repeated,],file.path(out,"repeated_vM25_names.tsv.gz"))
first <- genes[!duplicated(genes$Name),]
mid <- (first$Start+first$End)/2/1e6
for (label in c("full","core")) {
  regions <- if (label=="full") areas else span
  inside <- rep(FALSE,nrow(first))
  for (i in seq_len(nrow(regions))) {
    inside <- inside | (first$chrom==regions$chrom[i] & mid>=regions$start_mb[i] & mid<regions$end_mb[i])
  }
  selected <- first[inside,c("chrom","Start","End","Name")]
  print(head(selected))
  write_precise(selected,file.path(out,paste0("genes_in_interval_",label,".tsv")))
  cat(label,nrow(selected),"unique gene names\n")
}

# 3. Assay imbalances are calculated on the historical three-digit
# table. The genotype-arm difference is mutant minus control.
excess <- subset(cohorts,chrom!="chrX" & abs(dose_diff)>=.5 & n_mut>=2L & n_ctrl>=2L)
excess$group <- paste(excess$assay,ifelse(excess$dose_diff>0,"mut_more","ctrl_more"),sep="|")
runs <- consecutive(excess)
print(subset(runs,n_windows>=3L))
write_precise(runs,file.path(out,"cohort_imbalance_runs.tsv"))
cat("Saved",nrow(intervals),"scan regions and",nrow(runs),"assay runs to",out,"\n")
