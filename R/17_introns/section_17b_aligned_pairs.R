# 17_introns/section_17b_aligned_pairs.R
# How many paired fragments fit within a single intronic tenth?
# Unit    One query name per library. Local windows also receive strand-specific
#         base totals, counted once per fragment even for overlapping mates.
# Inputs  10a sample identities, 17a SAF, 14 adult BAMs and optional 18a windows
# Outputs 17_introns/tables/intron_pairs_*, per-library pairs, 18_local_rna/tiles/
# From research/R in cleave run   Rscript 17_introns/section_17b_aligned_pairs.R

suppressPackageStartupMessages({library(Rsamtools); library(cigarillo)})
source("17_introns/paired_alignments.R")
source("18_local_rna/tile_measurements.R")
out <- "17_introns/tables"
count_dir <- "17_introns/pairs"
tile_dir <- "18_local_rna/tiles"
bam_dir <- "/data2/rs_256/rnaseq/mouse/aligned"
include_local_tiles <- TRUE
dir.create(count_dir,recursive = TRUE,showWarnings = FALSE)
if (include_local_tiles) dir.create(tile_dir,recursive = TRUE,showWarnings = FALSE)

# 17b.1  Link each masked sequence piece to a unique region and strand
annotation <- read.delim(file.path(out,"intron.saf"))
regions <- read.delim(file.path(out,"intron_regions.tsv.gz"))
annotation$code <- match(annotation$GeneID,regions$GeneID)
plus_gene <- annotation$Strand[match(regions$GeneID,annotation$GeneID)] == "+"
stopifnot(!anyNA(annotation$code),!anyNA(plus_gene),
          all(plus_gene[annotation$code] == (annotation$Strand == "+")))
chromosomes <- paste0("chr",1:19)
pieces <- split(annotation,annotation$Chr)
m <- read.delim("10_rna/tables/public_rnaseq_biology.tsv")
adult <- m[m$stage == "adult", ]
adult <- adult[order(adult$condition,adult$public_name), ]
if (include_local_tiles) {
  sites <- read.delim("18_local_rna/tables/tile_sites.tsv")
  stopifnot(identical(sites$id,seq_len(nrow(sites))-1L))
}

# 17b.2  Compare two assignment rules on the same alignments
# Each chromosome can be processed independently because a mate on another
# chromosome is excluded. Require full containment of every *aligned* block
# for introns, while any aligned base can contribute to a local tile.
# Read one chromosome at a time to bound working memory.
count_library <- function(sample, accession) {
  bam <- file.path(bam_dir,paste0(sample,"_Aligned.sortedByCoord.out.bam"))
  index <- idxstatsBam(bam)
  mapped <- sum(index$mapped)
  records <- mapped + sum(index$unmapped)
  intron_counts <- matrix(0L,nrow(regions),6L,
    dimnames = list(regions$GeneID,c("sense","opposite","soft_clipped","insertion","overlap","no_clip_or_insertion")))
  eligible_intron <- 0
  if (include_local_tiles) {
    n <- j <- matrix(0L,nrow(sites),2L,dimnames = list(NULL,c("+","-")))
    b <- array(0L,c(nrow(sites),2L,16L),dimnames = list(NULL,c("+","-"),NULL))
    tile_qc <- data.frame(sample,accession,bam,size = file.size(bam),n = nrow(sites),records,
      eligible = 0,pairs = 0,single = 0,inconsistent = 0,genomic_fragments = 0,duplicate_flag = 0,max_pending = 0)
  }
  for (chr in chromosomes) {
    size <- index$seqlength[match(chr,index$seqnames)]
    reads <- read_chromosome(bam, chr, size)
    pairs <- pair_indices(reads)
    blocks <- aligned_blocks(reads)
    # A mapped mate must share the gene, tenth and strand. At least one
    # mate must reach MAPQ 30. Exclude any spliced pair from this measurement.
    assigned <- intron_assignment(reads,blocks,pieces[[chr]])
    eligible_intron <- eligible_intron + sum(!is.na(assigned))
    contributions <- count_intronic_pairs(reads,pairs,assigned,plus_gene)
    intron_counts <- intron_counts + contributions

    if (include_local_tiles) {
      # The separate tile analysis uses *each* read's MAPQ and retains
      # splices. Only fragments with matching orientation contribute.
      local <- bitwAnd(reads$flag,1L) != 0L & reads$mapq >= 30L
      if (!all(local)) {
        reads <- reads[local, ]
        pairs <- pair_indices(reads)
        blocks <- aligned_blocks(reads)
      }
      tile_qc$eligible <- tile_qc$eligible + nrow(reads)
      tile_qc$pairs <- tile_qc$pairs + length(pairs$a)
      tile_qc$single <- tile_qc$single + length(pairs$single)
      tile_qc$genomic_fragments <- tile_qc$pairs + tile_qc$single
      tile_qc$duplicate_flag <- tile_qc$duplicate_flag + sum(bitwAnd(reads$flag,1024L) != 0L)
      tile_qc$max_pending <- max(tile_qc$max_pending,pairs$max_pending)
      here <- which(sites$chrom == chr)
      tiles <- tile_measurements(reads,blocks,pairs,sites[here, ],size)
      n[here, ] <- tiles$n
      j[here, ] <- tiles$j
      b[here, , ] <- tiles$b
    }
    cat(format(Sys.time(),tz = "UTC"),sample,chr,nrow(reads),"unique reads,",
        sum(contributions[,1:2]),"intronic pairs\n")
  }
  stopifnot(all(intron_counts[,"soft_clipped"] <= intron_counts[,"sense"]))
  write_counts <- data.frame(GeneID = regions$GeneID,intron_counts)
  readr::write_tsv(write_counts,file.path(count_dir,paste0(sample,".tsv.gz")),num_threads = 1)
  summary <- data.frame(sample, bam, bytes = file.size(bam), n = records,mapped,eligible = eligible_intron,
    assigned = sum(intron_counts[,1:2]), sense = sum(intron_counts[,"sense"]),
    opposite = sum(intron_counts[,"opposite"]),soft_clipped = sum(intron_counts[,"soft_clipped"]),
    plain = sum(intron_counts[,"no_clip_or_insertion"]))
  if (include_local_tiles) {
    stopifnot(tile_qc$eligible == 2 * tile_qc$pairs + tile_qc$single)
    saveRDS(list(n = n,j = j,b = b),file.path(tile_dir,paste0(sample,".rds")))
    write.table(tile_qc,file.path(tile_dir,paste0(sample,"_qc.tsv")),
                sep = "\t",quote = FALSE,row.names = FALSE)
  }
  summary
}

# 17b.3  Inspect the first library before combining the group
first <- count_library(adult$public_name[1],adult$accession[1])
print(first)
rest <- lapply(2:nrow(adult),function(i) count_library(adult$public_name[i],adult$accession[i]))
summary <- rbind(first,do.call(rbind,rest))
print(summary[c("sample","eligible","sense","opposite","soft_clipped")])
write.table(summary,file.path(out,"intron_pairs_depth.tsv"),sep = "\t",quote = FALSE,row.names = FALSE)

# 17b.4  Preserve the four original matrices for the position models
counts <- lapply(setNames(adult$public_name,adult$public_name),function(sample) {
  table <- read.delim(file.path(count_dir,paste0(sample,".tsv.gz")))
  stopifnot(identical(table$GeneID,regions$GeneID))
  table
})
for (measurement in c("sense","opposite","no_clip_or_insertion","overlap")) {
  matrix <- data.frame(regions,lapply(counts,function(x) x[[measurement]]),check.names = FALSE)
  readr::write_tsv(matrix,file.path(out,paste0("intron_pairs_",measurement,".tsv.gz")),num_threads = 1)
}
if (include_local_tiles) {
  audit <- lapply(adult$public_name,function(s) read.delim(file.path(tile_dir,paste0(s,"_qc.tsv"))))
  write.table(do.call(rbind,audit),"18_local_rna/tables/tile_bam_qc.tsv",
              sep = "\t",quote = FALSE,row.names = FALSE)
}
cat("RNA count matrices saved under",out,"\n")
