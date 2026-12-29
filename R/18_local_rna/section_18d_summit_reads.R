# 18_local_rna/section_18d_summit_reads.R
# Which fragments and splice endpoints are present around each summit?
# Unit    One adult STAR query name per site, stratified by RNA strand
# Inputs  10a adult samples, 18b sites, indexed original STAR BAMs on EC2
# Outputs 18_local_rna/tables/counts.tsv.gz, profiles.rds, junctions.tsv.gz and bam_inputs.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18d_summit_reads.R

suppressPackageStartupMessages({library(Rsamtools);library(cigarillo);library(dplyr)})
source("17_introns/paired_alignments.R")
source("18_local_rna/tile_measurements.R")
source("18_local_rna/indexed_reads.R")
out <- "18_local_rna/tables"
site_path <- file.path(out,"sites.tsv")
bam_dir <- "/data2/rs_256/rnaseq/mouse/aligned"
sites <- read.delim(site_path)
meta <- read.delim("10_rna/tables/public_rnaseq_biology.tsv")
adult <- meta %>% filter(stage == "adult") %>% arrange(public_name)
sizes <- read.delim("/data2/codex/work/reference_data/mm10.fa.fai",header = FALSE)
lengths <- setNames(sizes[[2]],sizes[[1]])
stopifnot(!anyDuplicated(sites$site_id),identical(as.integer(table(adult$condition)),c(7L,7L)))

# 18d.1  Trace the fragments around Dach1
# Reads may span the region in the BAM index but skip it in their CIGAR.
# Keep aligned bases separately from the unaligned segment of each intron.
example <- sites[sites$site_id == "r361", ]
example_bam <- file.path(bam_dir,"RNAseqLateMut1_Aligned.sortedByCoord.out.bam")
local_reads <- fetch_local(example_bam,example)
pass <- eligible_local(local_reads,example)
print(head(pass[c("qname","pos","cigar","plus","r1","r2")]))
print(summit_reads(example_bam,example,lengths[example$chrom],"RNAseqLateMut1")$counts)

# 18d.2  Repeat the indexed measurement at all sites
# A site can have zero fragments on both strands. Pre-allocate all forty
# bins for every site and library so those zeros stay in each denominator.
extract_library <- function(sample,accession) {
  bam <- file.path(bam_dir,paste0(sample,"_Aligned.sortedByCoord.out.bam"))
  index <- idxstatsBam(bam)
  chr <- paste0("chr",1:19)
  stopifnot(all(index$seqlength[match(chr,index$seqnames)] == lengths[chr]))
  audit <- data.frame(sample,accession,bam,bam_bytes = file.size(bam),
                      index_bytes = file.size(paste0(bam,".bai")),
                      mapped_records = sum(index$mapped),unmapped_records = sum(index$unmapped))
  by_chr <- split(seq_len(nrow(sites)),sites$chrom)
  b <- array(0L,c(nrow(sites),2,40))
  measurements <- list()
  for (chrom in names(by_chr)) {
    rows <- by_chr[[chrom]]
    result <- summit_reads(bam,sites[rows, ],lengths[chrom],sample)
    b[rows,, ] <- result$b
    measurements[[chrom]] <- result
  }
  counts <- bind_rows(lapply(measurements,"[[","counts"))
  counts <- counts[match(sites$site_id,counts$site_id), ]
  stopifnot(identical(counts$site_id,sites$site_id))
  junctions <- bind_rows(lapply(measurements,"[[","junctions"))
  totals <- bind_rows(lapply(measurements,"[[","qc"))
  audit <- cbind(audit,as.data.frame(as.list(colSums(totals))),n_junction_rows = nrow(junctions))
  print(audit[c("sample","eligible","fragments_with_local_aligned_bases","n_junction_rows")])
  list(counts = counts,b = b,junctions = junctions,audit = audit)
}
measurements <- Map(extract_library,adult$public_name,adult$accession)
counts <- bind_rows(lapply(measurements,"[[","counts"))
junctions <- bind_rows(lapply(measurements,"[[","junctions"))
input_qc <- bind_rows(lapply(measurements,"[[","audit"))
profiles <- array(0L,c(nrow(sites),nrow(adult),2,40),
                  dimnames = list(sites$site_id,adult$public_name,c("+","-"),profile_bins[,1]))
for (i in seq_along(measurements)) profiles[,i,, ] <- measurements[[i]]$b
stopifnot(nrow(counts) == nrow(sites)*nrow(adult),!anyDuplicated(counts[c("site_id","sample")]))
readr::write_tsv(counts,file.path(out,"counts.tsv.gz"),num_threads = 1)
readr::write_tsv(junctions,file.path(out,"junctions.tsv.gz"),num_threads = 1)
readr::write_tsv(input_qc,file.path(out,"bam_inputs.tsv"),num_threads = 1)
saveRDS(list(base = profiles,bins = profile_bins),file.path(out,"profiles.rds"))
cat("Saved",nrow(counts),"library-site counts and",nrow(junctions),"junctions to",out,"\n")
