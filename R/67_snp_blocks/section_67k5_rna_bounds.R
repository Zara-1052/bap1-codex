# 67_snp_blocks/section_67k5_rna_bounds.R
# Which adult genes can reach 20 pooled RNA reads at the DNA-supported sites?
# Unit    A possible ALT site and RNA library, then one overlapping adult gene.
# Inputs  67k4 DNA candidates, 67k3 carrier classes, 67b BAMs, 10d BED gene models.
# Outputs 67_snp_blocks/tables/ase_{rna_observations,possible_counts,limits}.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67k5_rna_bounds.R

source("shared/precision.R")
source("67_snp_blocks/read_sites.R")
out <- "67_snp_blocks/tables"
genes <- read.delim("10_rna/tables/salmon_adult_adjusted_genes.tsv")
sites <- read.delim(file.path(out,"ase_possible_sites.tsv"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
carrier <- subset(read.delim(file.path(out,"rna_carriers.tsv")),genotype=="mut" & carrier)
rna <- libraries[match(unique(carrier$lib),libraries$lib),]
chr <- "chr8"
chromosomes <- paste0("chr",c(1:19,"X"))
grid <- 7*2^28+sort(unique(sites$pos0))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)
stopifnot(!anyNA(rna$lib),length(grid)>0L,all(rna$sorted))
load_bam_decoder()

# 1. Query from the chromosome start through the last candidate base.
# This includes every earlier record sharing a duplicate key, even if
# splicing moves all of its aligned bases outside the target interval.
# Count raw alleles at possible sites. The non-reference allele must
# match the DNA candidate. A different allele contributes no evidence.
assay_rna <- function(row) {
  local <- file.path(tempdir(),paste0(row$lib,".bam"))
  stopifnot(system2("samtools",c("view","-b","-o",local,row$bam,"chr8:1-69000000"))==0L)
  row$bam <- local
  observed <- count_library_bases(row,grid,chromosomes)
  x <- matrix(0L,length(grid),5L,dimnames=list(NULL,colnames(observed$bases)))
  x[observed$index,] <- observed$bases
  i <- match(7*2^28+sites$pos0,grid)
  data.frame(lib=row$lib,sites[c("pos0","ref","alt")],
    rna_ref=x[cbind(i,match(sites$ref,colnames(x)))],rna_alt=x[cbind(i,match(sites$alt,colnames(x)))])
}
series <- parallel::mclapply(seq_len(nrow(rna)),function(i) assay_rna(rna[i,]),mc.cores=workers)
bad <- which(!vapply(series,is.data.frame,TRUE))
if (length(bad)) stop(rna$lib[bad[1]]," ",series[[bad[1]]])
observations <- do.call(rbind,series)
print(aggregate(cbind(rna_ref,rna_alt)~lib,observations,sum))
write_precise(observations,file.path(out,"ase_rna_observations.tsv"))

# 2. Only carrier mutants contribute RNA. Keep the extended and core
# selections separate so a different threshold remains easy to inspect.
spans <- unique(carrier[c("start_mb","end_mb")])
pool <- function(lo,hi) {
  members <- carrier$lib[carrier$start_mb==lo & carrier$end_mb==hi]
  d <- subset(observations,lib %in% members & pos0>=lo*1e6 & pos0<hi*1e6)
  measured <- aggregate(cbind(rna_ref,rna_alt)~pos0+ref+alt,d,sum)
  joint <- merge(sites,measured,by=c("pos0","ref","alt"))
  stopifnot(nrow(joint)==nrow(measured))
  data.frame(start_mb=lo,end_mb=hi,joint,rna_reads=joint$rna_ref+joint$rna_alt)
}
pooled <- do.call(rbind,Map(pool,spans$start_mb,spans$end_mb))
print(head(pooled))
write_precise(pooled,file.path(out,"ase_possible_counts.tsv"))

# 3. Calculate an upper bound before restricting to the strain panel.
# At a multiallelic position this bound can use only the allele with
# the largest RNA depth. For a corrected interval use [start,end).
# The historical calculation included one extra base at start - 1.
upper_bound <- function(lo,hi,repaired) {
  d <- subset(pooled,start_mb==lo & end_mb==hi)
  eligible <- subset(genes,in_model & chrom==chr & end>lo*1e6 & start<hi*1e6)
  measures <- lapply(seq_len(nrow(eligible)),function(i) {
    g <- eligible[i,]
    first <- if (repaired) g$start else g$start-1L
    x <- d[d$pos0>=first & d$pos0<g$end,]
    max_reads <- if (nrow(x)) sum(tapply(x$rna_reads,x$pos0,max)) else 0L
    data.frame(start_mb=lo,end_mb=hi,repaired,g[c("gene_id","gene_symbol","start","end")],
      alleles=nrow(x),positions=length(unique(x$pos0)),with_rna=length(unique(x$pos0[x$rna_reads>0])),
      upper_reads=max_reads,can_reach_20=max_reads>=20L)
  })
  do.call(rbind,measures)
}
limits <- do.call(rbind,lapply(c(FALSE,TRUE),function(repaired)
  do.call(rbind,Map(upper_bound,spans$start_mb,spans$end_mb,MoreArgs=list(repaired=repaired)))))
print(with(limits,table(start_mb,repaired,can_reach_20)))
print(subset(limits,start_mb==49 & repaired & can_reach_20))
write_precise(limits,file.path(out,"ase_limits.tsv"))
cat("A sufficient upper bound does not establish membership. Saved bounds in",out,"\n")
