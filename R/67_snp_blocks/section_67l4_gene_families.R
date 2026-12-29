# 67_snp_blocks/section_67l4_gene_families.R
# Do segregating non-B6 windows coincide with Hox or sensory-gene clusters?
# Unit    One gene symbol, then one family within the 1 Mb window containing its gene start.
# Inputs  vM25 gene BED, 67h library dosage and 67i mutant-control animal tests.
# Outputs 67_snp_blocks/tables/gene_family_{assignments,windows}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67l4_gene_families.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
annotation <- Sys.getenv("MGP_GENE_BED","/data2/codex/repos/emseq-repo/data/gencode.vM25.mouse.genes.annotation.bed")
genes <- read.delim(annotation)
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
measured <- readRDS(file.path(out,"library_windows.rds"))
scan <- read.delim(file.path(out,"window_genotype_tests.tsv.gz"))
patterns <- c(Hox="^Hox[abcd][0-9]",Vmn1r="^Vmn1r",Vmn2r="^Vmn2r",Olfr="^Olfr",Skint="^Skint",
              Mup="^Mup[0-9]",Esp="^Esp[0-9]",Scgb="^Scgb")
data.table::setDTthreads(1L)

# 1. Match names to the original family definitions. A repeated name
# contributes only at its first coordinate, regardless of its strand.
# Label sparse clusters rather than dropping them from the assignment table.
members <- do.call(rbind,lapply(names(patterns),function(family) {
  g <- genes[grepl(patterns[[family]],genes$Name),]
  g$chrom <- paste0("chr",g$Chromosome)
  g$mb <- g$Start%/%1000000L
  g$first <- !duplicated(g$Name)
  g$n_genes <- ave(as.integer(g$first),g$chrom,g$mb,FUN=sum)
  g$minimum <- if (family=="Hox") 1L else 3L
  g$retain <- g$first & g$n_genes>=g$minimum
  data.frame(family,g)
}))
print(with(members,table(family,retain)))
write_precise(members,file.path(out,"gene_family_assignments.tsv"))
windows <- unique(subset(members,retain,select=c(family,chrom,mb,n_genes)))
windows <- windows[order(match(windows$family,names(patterns)),windows$chrom,windows$mb,method="radix"),]

# 2. Count non-B6 carriers in the measured colony libraries.
# The four developmental controls are a separate comparison. Their
# calls do not contribute to either genotype column below.
colony <- subset(libraries,assay!="DevWT_H2AK119ub")$lib
key <- function(x) paste(x$chrom,x$mb,sep=":")
i <- match(key(windows),rownames(measured$dose))
support <- measured$dose[i,colony,drop=FALSE]
n <- rowSums(!is.na(support))
windows$frac_colony_libs_nonB6 <- rowSums(support>0,na.rm=TRUE)/n
windows$libs_scored <- as.integer(n)
print(subset(windows,family=="Hox"))
print(subset(windows,libs_scored==0))

# 3. The animal-level denominator counts a multi-assay animal once.
# Carry the original rounded two-sided P value into the displayed
# family table. Full precision remains available in 67i tests.rds.
j <- match(key(windows),key(scan))
fields <- c("p_carrier","mut_carriers","n_mut","ctrl_carriers","n_ctrl")
windows[fields] <- scan[j,fields]
print(subset(windows,frac_colony_libs_nonB6>0))
write_precise(windows,file.path(out,"gene_family_windows.tsv"))
cat("Saved",nrow(windows),"family-window comparisons in",out,"\n")
