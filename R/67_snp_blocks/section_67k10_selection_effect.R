# 67_snp_blocks/section_67k10_selection_effect.R
# What changes if every DNA-supported mismatch is eligible, irrespective of strain membership?
# Unit    A site or adult gene compared across two site definitions in one chr8 span.
# Inputs  67k3 controls, 67k4–5 possible SNPs, both 67k8 runs and 10d transcript spans.
# Outputs 67_snp_blocks/tables/{ase_span_changes,ase_gene_changes,ase_overlaps,carrier_positions}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67k10_selection_effect.R

source("shared/precision.R")
out <- "67_snp_blocks/tables"
released <- "67_snp_blocks/alleles_from_summary"
candidate <- "67_snp_blocks/alleles_from_candidates"
logs <- "../reviews/opus_audit/snp_blocks/logs"
genes <- subset(read.delim("10_rna/tables/salmon_adult_adjusted_genes.tsv"),in_model & chrom=="chr8")
observed <- read.delim(file.path(out,"ase_possible_counts.tsv"))
masked <- Sys.getenv("BAP1_LAB_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
data.table::setDTthreads(1L)

# 1. The two totals refer to different sets of sites. Their difference
# measures sensitivity to missing panel information. Candidate sites
# can include sequencing errors or alignments from other loci.
history <- read.delim(file.path(released,"ase_span.tsv"))
current <- read.delim(file.path(candidate,"ase_span.tsv"))
site_count <- function(suffix) {
  lines <- readLines(file.path(logs,paste0("ase_check",suffix,".log")))
  summary <- grep("^span chr8",lines,value=TRUE)
  as.integer(sub(".*donor-alt sites ([0-9]+) .*","\\1",summary))
}
history$donor_sites <- vapply(c("","_44_69"),site_count,integer(1))
cols <- c("start_mb","end_mb","donor_sites","rna_reads","rna_alt")
difference <- merge(history[cols],current[cols],by=c("start_mb","end_mb"),
                    suffixes=c("_panel","_all"))
difference$extra_sites <- with(difference,donor_sites_all-donor_sites_panel)
difference$extra_reads <- with(difference,rna_reads_all-rna_reads_panel)
difference$extra_ALT <- with(difference,rna_alt_all-rna_alt_panel)
difference$extra_fraction <- with(difference,extra_ALT/extra_reads)
print(difference)
write_precise(difference,file.path(out,"ase_span_changes.tsv"))

# 2. Check both loss and gain of nominal hits. The pooled reference
# changes too, so the P value can change even for identical counts.
outcomes <- function(folder) {
  d <- read.delim(file.path(folder,"allele_decisions.tsv"))
  d[!d$repaired,c("start_mb","gene","p","nominal","q","within_span")]
}
changes <- merge(outcomes(released),outcomes(candidate),all=TRUE,by=c("start_mb","gene"),
                 suffixes=c("_panel","_all"))
print(with(changes,table(start_mb,nominal_panel,nominal_all,useNA="always")))
write_precise(changes,file.path(out,"ase_gene_changes.tsv"))

# 3. Distinguish an allelic imbalance at a genomic base from an
# imbalance in a particular transcript. Assign each candidate to
# *all* covering gene models, with correct zero-based BED starts.
sites <- subset(observed,start_mb==44L)
base <- GenomicRanges::GRanges("chr8",IRanges::IRanges(sites$pos0+1L,width=1L))
sites$masked_N <- as.character(Rsamtools::scanFa(masked,base))=="N"
spans <- GenomicRanges::GRanges("chr8",IRanges::IRanges(genes$start+1L,genes$end))
overlap <- GenomicRanges::findOverlaps(base,spans)
i <- S4Vectors::queryHits(overlap)
j <- S4Vectors::subjectHits(overlap)
sites$genes <- tabulate(i,nbins=nrow(sites))
mappings <- data.frame(sites[i,],genes[j,c("gene_symbol","gene_id","strand")],row.names=NULL)
print(table(sites$masked_N))
print(subset(mappings,gene_symbol %in% c("Galnt7","RP23-383A10.9")))
write_precise(mappings,file.path(out,"ase_overlaps.tsv"))

# 4. In the independent single-control check locate each carrier
# within the six non-carrier counts before interpreting the ratio.
counts <- read.delim(file.path(out,"carrier_gene_counts.tsv"))
calls <- subset(read.delim(file.path(out,"rna_carriers.tsv")),start_mb==49L)
controls <- with(calls,lib[genotype=="ctrl" & !carrier])
linked <- with(calls,lib[genotype=="ctrl" & carrier])
mutants <- with(calls,lib[genotype=="mut"])
stopifnot(length(linked)==1L)
baseline <- as.matrix(counts[controls])
positions <- data.frame(gene=counts$gene_symbol,carrier=counts[[linked]],
  low=apply(baseline,1,min),high=apply(baseline,1,max),mutant_mean=rowMeans(counts[mutants]))
positions$inside <- with(positions,carrier>=low & carrier<=high)
print(positions)
write_precise(positions,file.path(out,"carrier_positions.tsv"))
cat("Saved the two span comparisons and the shared-site assignments to",out,"\n")
