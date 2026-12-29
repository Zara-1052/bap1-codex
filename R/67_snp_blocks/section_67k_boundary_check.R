# 67_snp_blocks/section_67k_boundary_check.R
# Can the one extra upstream base in the historical allele-specific test contribute a site?
# Unit    One nucleotide preceding an overlapping adult gene in the 44–69 Mb chr8 span.
# Inputs  10d zero-based gene starts, 67b carrier-screen DNA BAMs and full mouse sequence.
# Outputs 67_snp_blocks/tables/{boundary_genes,boundary_evidence,boundary_sites}.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67k_boundary_check.R

source("shared/precision.R")
source("67_snp_blocks/read_sites.R")
out <- "67_snp_blocks/tables"
genes <- read.delim("10_rna/tables/salmon_adult_adjusted_genes.tsv")
libraries <- read.delim(file.path(out,"libraries.tsv"))
names <- c(paste0("ATACmut",2:6),paste0("Ring1Bmut",1:4))
dna <- libraries[match(names,libraries$lib),]
stopifnot(identical(names,dna$lib),all(dna$sorted))
full <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10_full/mm10.fa")
span <- c(44000000L,69000000L)
chr <- "chr8"
chromosomes <- paste0("chr",c(1:19,"X"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)

# 1. Section 10a already converted GTF starts to zero-based positions.
# Subtracting one again includes exactly the base at start-1. A gene
# whose extra base lies outside the analysis span receives no extra site.
eligible <- subset(genes,in_model & chrom==chr & end>span[1] & start<span[2],
                   select=c(gene_id,gene_symbol,chrom,start,end))
eligible$extra_zero_based <- eligible$start-1L
eligible$extended <- eligible$extra_zero_based>=span[1]
eligible$core <- eligible$extra_zero_based>=49000000L
write_precise(eligible,file.path(out,"boundary_genes.tsv"))
positions <- sort(unique(eligible$extra_zero_based[eligible$extended]))
grid <- 7*2^28+positions
target <- GenomicRanges::GRanges(chr,IRanges::IRanges(positions+1L,width=1L))
reference <- as.character(Rsamtools::scanFa(full,target))
cat(nrow(eligible),"overlapping genes and",length(positions),"extra eligible positions\n")

# 2. Query the contiguous genomic region, keeping coordinate order and
# all duplicate keys around the candidate positions. Then use precisely
# the 67e read filters, overlap approximation and quality thresholds.
load_bam_decoder()
measure <- function(row) {
  local <- file.path(tempdir(),paste0(row$lib,".bam"))
  stopifnot(system2("samtools",c("view","-b","-o",local,row$bam,"chr8:43000001-70000000"))==0L)
  row$bam <- local
  data <- count_library_bases(row,grid,chromosomes)
  evidence <- matrix(0L,length(grid),5L,dimnames=list(NULL,colnames(data$bases)))
  evidence[data$index,] <- data$bases
  data.frame(lib=row$lib,chrom=chr,pos0=positions,reference,evidence,row.names=NULL)
}
observed <- parallel::mclapply(seq_len(nrow(dna)),function(i) measure(dna[i,]),mc.cores=workers)
bad <- which(!vapply(observed,is.data.frame,TRUE))
if (length(bad)) stop(dna$lib[bad[1]]," ",observed[[bad[1]]])
evidence <- do.call(rbind,observed)
write_precise(evidence,file.path(out,"boundary_evidence.tsv"))

# 3. Regardless of panel membership, a site must reach ten REF+ALT
# reads and at least 25 percent ALT in these nine DNA libraries. Test
# every possible alternative. No additional assumptions about ancestry
# are needed if none can reach the minimum.
pooled <- aggregate(cbind(A,C,G,T)~chrom+pos0+reference,evidence,sum)
alphabet <- c("A","C","G","T")
counts <- as.matrix(pooled[alphabet])
where <- cbind(seq_len(nrow(pooled)),match(pooled$reference,alphabet))
pooled$ref <- counts[where]
counts[where] <- 0L
pooled$largest_alt <- apply(counts,1,max)
pooled$possible <- with(pooled,ref+largest_alt>=10L & 4*largest_alt>=ref+largest_alt)
print(table(pooled$possible,useNA="ifany"))
print(head(pooled[order(-pooled$largest_alt),]))
write_precise(pooled,file.path(out,"boundary_sites.tsv"))
cat("Saved gene and nucleotide checks to",out,"\n")
