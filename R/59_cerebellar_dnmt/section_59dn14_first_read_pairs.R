# 59_cerebellar_dnmt/section_59dn14_first_read_pairs.R
# Can the logged mate pairs be placed with a unique converted 32-base seed on each side?
# Unit: one actual first read pair per run, distinct from the missing complete read sets.
# Inputs: 59dn13 logged pairs, full 66-contig mm10 FASTA and 04a autosomal identities.
# Outputs: 59_cerebellar_dnmt/raw/{first_seeds,first_placements,contig_checks}.tsv.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn14_first_read_pairs.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/protected_seeds.R")
pairs <- readRDS(file.path(dnmt_raw,"logged_pairs.rds"))
reference <- read.delim("04_reference/tables/sequence.tsv")
contigs <- read.delim(paste0(mm10_complete,".fai"),header=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stopifnot(nrow(contigs)==66L,!anyDuplicated(contigs$V1),all(autosomes %in% contigs$V1))

# 1. Collapse C to T after orienting the second mate. A seed
# present in several reads needs only one search of the genome.
seeds <- pair_seeds(pairs)
queries <- unique(na.omit(c(seeds$first,seeds$second)))
print(data.frame(run=pairs$run,seeds))
stopifnot(all(nchar(queries)==32L))

# 2. Compare each complete autosome to the original lab reference
# recorded in 04a. Search the other contigs as well, since a repeated
# seed there disqualifies a seemingly unique autosomal assignment.
scan_reference <- function(j) {
  chr <- contigs$V1[j]
  n <- contigs$V2[j]
  chromosome <- full_contig(mm10_complete,chr,n)
  sha <- paste0(openssl::sha256(charToRaw(as.character(chromosome))))
  if (chr %in% autosomes) {
    stopifnot(sha==reference$sha_full[match(chr,reference$chrom)])
  }
  hits <- contig_seeds(queries,chromosome,chr)
  if (chr %in% autosomes) cat(chr,n,"bases,",sum(hits$hits),"seed occurrences\n")
  list(hits=hits,reference=data.frame(chrom=chr,bases=n,autosomal=chr %in% autosomes,sha))
}
by_chrom <- parallel::mclapply(seq_len(nrow(contigs)),scan_reference,mc.cores=workers)
bad <- which(!vapply(by_chrom,is.list,TRUE))
if (length(bad)) stop(by_chrom[[bad[1]]])
hits <- bind_rows(lapply(by_chrom,"[[","hits"))
checked <- bind_rows(lapply(by_chrom,"[[","reference"))
write_precise(hits,file.path(dnmt_raw,"first_seeds.tsv"))
write_precise(checked,file.path(dnmt_raw,"contig_checks.tsv"))

# 3. Keep the first reason for exclusion next to each read pair.
# The remaining mismatches, deduplication and filter tests are in 16.
placements <- seed_pairs(pairs,seeds,hits)
print(placements)
write_precise(placements,file.path(dnmt_raw,"first_placements.tsv"))
cat("Checked the first four logged pairs only across",nrow(checked),"contigs under",dnmt_raw,"\n")
