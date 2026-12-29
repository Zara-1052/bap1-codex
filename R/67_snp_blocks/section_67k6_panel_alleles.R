# 67_snp_blocks/section_67k6_panel_alleles.R
# Which strain SNPs carry enough DNA and RNA to test allelic balance in each gene?
# Unit    One unsuspicious panel site, assigned to zero or more adult gene spans.
# Inputs  Full strain files from 67d/f or 67k4/5 candidates, 67k3 RNA carriers and 10d gene models.
# Outputs 67_snp_blocks/alleles_from_{sites,candidates}/{donor_sites.tsv.gz,ase_counts.tsv,ase_span.tsv}.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67k6_panel_alleles.R

source("shared/precision.R")
panel <- Sys.getenv("ASE_PANEL","candidates")
stopifnot(panel %in% c("sites","candidates"))
out <- paste0("67_snp_blocks/alleles_from_",panel)
folder <- "67_snp_blocks/counts"
chromosomes <- paste0("chr",c(1:19,"X"))
paths <- file.path("67_snp_blocks/sites",paste0(chromosomes,".rds"))
if (panel=="sites" && !all(file.exists(paths))) stop("Missing 67d sites. Use 67k7 to test the released allele summaries.")
carrier <- subset(read.delim("67_snp_blocks/tables/rna_carriers.tsv"),genotype=="mut" & carrier)
genes <- read.delim("10_rna/tables/salmon_adult_adjusted_genes.tsv")
dna <- c(paste0("ATACmut",2:6),paste0("Ring1Bmut",1:4))
spans <- unique(carrier[c("start_mb","end_mb")])
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)

# 1. In this analysis only, the panel includes masked N positions.
# Exclude likely reference errors but impose no classical-strain
# frequency requirement. Keep global indices to join the sparse reads.
if (panel=="sites") {
  offset <- sum(vapply(paths[1:7],function(p) nrow(readRDS(p)),integer(1)))
  chr8 <- as.data.frame(readRDS(paths[8L]))
  chr8$index <- offset+seq_len(nrow(chr8))
  possible <- subset(chr8,!refsus & pos0>=min(spans$start_mb)*1e6 & pos0<max(spans$end_mb)*1e6,
                     select=c(index,pos0,ref,alt,labN))
  print(table(possible$labN))
} else {
  # With no VCFs, retain all pre-screened sites from 67k4, including
  # sequence mismatches absent from the panel. This sensitivity can
  # include erroneous calls. It does not identify donor ancestry.
  possible <- read.delim("67_snp_blocks/tables/ase_possible_sites.tsv")
  possible$index <- seq_len(nrow(possible))
  raw <- read.delim("67_snp_blocks/tables/ase_rna_observations.tsv")
  stopifnot(!anyDuplicated(possible$pos0),!anyDuplicated(raw[c("lib","pos0")]))
}
pool_reads <- function(libs,sites) {
  counts <- matrix(0L,nrow(sites),2L,dimnames=list(NULL,c("ref","alt")))
  for (lib in libs) {
    if (panel=="sites") {
      x <- readRDS(file.path(folder,paste0(lib,".rds")))
    } else {
      bases <- raw[raw$lib==lib,]
      x <- data.frame(index=match(bases$pos0,possible$pos0),ref=bases$rna_ref,alt=bases$rna_alt)
      stopifnot(nrow(x)==nrow(possible),!anyNA(x$index))
    }
    j <- match(sites$index,x$index)
    ok <- !is.na(j)
    counts[ok,] <- counts[ok,,drop=FALSE]+as.matrix(x[j[ok],c("ref","alt")])
  }
  counts
}
if (panel=="sites") {
  total <- pool_reads(dna,possible)
  possible$dna_ref <- total[,"ref"]
  possible$dna_alt <- total[,"alt"]
}
possible$dna_reads <- possible$dna_ref+possible$dna_alt
possible$donor <- with(possible,dna_reads>=10L & 4*dna_alt>=dna_reads)
print(table(possible$donor))

# 2. Sum RNA across carrier mutants at the retained DNA sites.
# Keep all span positions outside genes in the binomial reference.
span_stats <- donors <- counts <- list()
for (i in seq_len(nrow(spans))) {
  lo <- spans$start_mb[i]
  hi <- spans$end_mb[i]
  sites <- subset(possible,pos0>=lo*1e6 & pos0<hi*1e6)
  libraries <- carrier$lib[carrier$start_mb==lo & carrier$end_mb==hi]
  d <- subset(sites,donor)
  rna <- pool_reads(libraries,d)
  d$rna_alt <- rna[,"alt"]
  d$rna_reads <- rowSums(rna)
  donors[[i]] <- data.frame(start_mb=lo,end_mb=hi,d)
  span_stats[[i]] <- data.frame(start_mb=lo,end_mb=hi,sites=nrow(sites),donor_sites=nrow(d),
    dna_alt_frac=sum(d$dna_alt)/sum(d$dna_reads),rna_reads=sum(d$rna_reads),rna_alt=sum(d$rna_alt))
  eligible <- subset(genes,in_model & chrom=="chr8" & end>lo*1e6 & start<hi*1e6)

  # 3. Multiple genes can overlap the same position. Compute both
  # start conventions before filtering on 20 RNA reads in 67k8.
  for (repaired in c(FALSE,TRUE)) {
    gene_counts <- lapply(seq_len(nrow(eligible)),function(j) {
      g <- eligible[j,]
      left <- if (repaired) g$start else g$start-1L
      m <- d$pos0>=left & d$pos0<g$end
      data.frame(start_mb=lo,end_mb=hi,repaired,gene_id=g$gene_id,donor_sites=sum(m),
        rna_reads=sum(d$rna_reads[m]),rna_alt=sum(d$rna_alt[m]),
        dna_alt_frac=sum(d$dna_alt[m])/max(1,sum(d$dna_reads[m])))
    })
    counts[[paste(i,repaired)]] <- do.call(rbind,gene_counts)
  }
}
print(do.call(rbind,span_stats))
write_precise(do.call(rbind,donors),file.path(out,"donor_sites.tsv.gz"))
write_precise(do.call(rbind,counts),file.path(out,"ase_counts.tsv"))
write_precise(do.call(rbind,span_stats),file.path(out,"ase_span.tsv"))
cat("Set ASE_INPUT to",out,"for the corresponding test in 67k8\n")
