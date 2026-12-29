# 16_external_rna/section_16b2_local_reads.R
# What raw-read operations produced the STAR and intronic measurements?
# Unit    A paired read from a single public run
# Inputs  16a manifest, 16b SAF, 17a disjoint pieces and a local SRA archive
#         or ENA FASTQ pair. These raw files were released after alignment.
# Outputs 16_external_rna/tables/local_inputs.tsv and, if available, a new
#         per-accession STAR, body, intron and QC directory
# From research/R in cleave run   Rscript 16_external_rna/section_16b2_local_reads.R

suppressPackageStartupMessages({library(Rsamtools); library(cigarillo)})
source("16_external_rna/public_alignments.R")
source("16_external_rna/paired_spots.R")
source("17_introns/paired_alignments.R")
bin <- "/home/ubuntu/miniconda3/envs/te_analysis/bin"
feature_counts <- "/home/ubuntu/miniconda3/envs/cleave/bin/featureCounts"
genome <- "/data2/rs_256/rnaseq/mouse/index"
local <- "/data2/codex/work/scratch/perturbation_rna"
scratch_root <- "/data2/bap1-r/work/rna"
tables <- "16_external_rna/tables"
annotation <- "16_external_rna/body_annotation"
sample_id <- "SRR39685817"
decoder <- "legacy_chunks"
threads <- 5L

# 16b2.1  Check file availability before choosing a route
# This script does no transfer. See 16a for archive URLs and checksums.
manifest <- read.delim(file.path(tables,"sample_manifest.tsv"),quote = "")
runs <- read.delim(file.path(tables,"retained_alignments.tsv"))
finished <- manifest[manifest$run_accession %in% runs$run_accession[runs$complete], ]
inventory <- finished[c("run_accession","assay","condition","rep")]
folders <- file.path(local,inventory$run_accession)
inventory$archive <- file.path(folders,paste0(inventory$run_accession,".sra"))
inventory$archive_present <- file.exists(inventory$archive)
inventory$ena_present <- file.exists(file.path(folders,"ena_R1.fastq.gz")) &
                         file.exists(file.path(folders,"ena_R2.fastq.gz"))
inventory$bam_present <- file.exists(file.path(folders,"Aligned.out.bam"))
print(with(inventory,table(assay,archive_present,ena_present,bam_present)))
readr::write_tsv(inventory,file.path(tables,"local_inputs.tsv"))
row <- finished[finished$run_accession == sample_id, ]
stopifnot(nrow(row) == 1L)
available <- inventory[inventory$run_accession == sample_id, ]
fans <- row$assay == "FANS"
clip <- if (fans) 0L else 5L
cat(sample_id,"requires",row$spots,"pairs and",row$bases,"bases. Clip",clip,"bases at each 5' end.\n")

# 16b2.2  Recover exon counts after the preparation-specific clip
# FANS requires a BAM for intronic counting. The first four completed FANS
# exon-only alignments also ran separately with --outSAMtype None.
align_public <- function(paths,destination,scratch,keep_bam) {
  flags <- if (keep_bam) c("--outSAMtype","BAM","Unsorted","--outSAMunmapped","None",
                          "--outSAMattributes","NH","HI","AS","nM","--outBAMcompression",1L)
           else c("--outSAMtype","None")
  args <- c("--runThreadN",threads,"--genomeDir",genome,"--genomeLoad","NoSharedMemory",
            "--readFilesIn",paths,"--readFilesCommand","zcat","--outFileNamePrefix",paste0(destination,"/"),
            "--outTmpDir",file.path(scratch,"STAR_tmp"),"--clip5pNbases",clip,clip,
            flags,"--quantMode","GeneCounts")
  cat("STAR",paste(args,collapse = " "),"\n")
  if (system2(file.path(bin,"STAR"),shQuote(args)) != 0L) stop("Mapping failed")
  star_measurements(destination,row$spots)
}

# 16b2.3  Whole-body featureCounts and strict intronic fragments measure
# different things. For a body require both mates mapped, primary, MAPQ at
# least 10 for one mate, reverse orientation. For an intronic fragment use
# the exact 17b definition including unique NH and MAPQ at least 30.
count_fans <- function(bam,destination,scratch) {
  sam <- function(args) {
    if (system2(file.path(bin,"samtools"),shQuote(args)) != 0L) stop("samtools failed")
  }
  sam(c("quickcheck","-v",bam))
  targets <- c(body = "gene_body.saf")
  if (sample_id %in% c("SRR39685817","SRR39685811")) targets["exons"] <- "exon_union.saf"
  for (label in names(targets)) {
    result <- file.path(destination,paste0(label,".tsv"))
    args <- c("-F","SAF","-a",file.path(annotation,targets[label]),"-o",result,
              "-p","--countReadPairs","-B","--primary","-s",2L,"-Q",10L,"-T",threads,"--tmpDir",scratch,bam)
    if (system2(feature_counts,shQuote(args)) != 0L) stop("Count failed for ",label)
    cat(label,sum(body_measurements(result)$pairs),"assigned pairs\n")
  }
  sorted <- file.path(scratch,"coordinate.bam")
  sam(c("sort","-@",max(1L,threads-1L),"-m","1536M","-l",1L,"-T",file.path(scratch,"sort_tmp"),"-o",sorted,bam))
  sam(c("quickcheck","-v",sorted))
  sam(c("index",sorted))
  saf <- read.delim("17_introns/tables/intron.saf")
  ids <- unique(saf$GeneID)
  saf$code <- match(saf$GeneID,ids)
  plus <- saf$Strand[match(ids,saf$GeneID)] == "+"
  index <- idxstatsBam(sorted)
  counts <- 0
  for (chr in unique(saf$Chr)) {
    reads <- read_chromosome(sorted,chr,index$seqlength[match(chr,index$seqnames)])
    blocks <- aligned_blocks(reads)
    assignment <- intron_assignment(reads,blocks,saf[saf$Chr == chr, ])
    counts <- counts + count_intronic_pairs(reads,pair_indices(reads),assignment,plus)
  }
  readr::write_tsv(data.frame(GeneID = ids,counts),file.path(destination,"intron_deciles.tsv"))
  print(colSums(counts))
}

# 16b2.4  With a verified local input create a new accession directory
# Check free space first. A coordinate sort and BAM index require scratch in
# addition to the alignment. Neither this script nor 16c modifies any archive.
if (available$archive_present || available$ena_present) {
  scratch <- file.path(scratch_root,paste0("public_",sample_id))
  destination <- file.path("16_external_rna","realigned",sample_id)
  stopifnot(!dir.exists(scratch),!dir.exists(destination))
  dir.create(scratch,recursive = TRUE)
  dir.create(destination,recursive = TRUE)
  Sys.setenv(NCBI_SETTINGS = file.path(scratch,"ncbi_settings"))
  if (available$archive_present) {
    paths <- file.path(scratch,paste0("sra_R",1:2,".fastq.gz"))
    decoded <- decode_public(row,available$archive,paths,bin,scratch,decoder)
    readr::write_tsv(decoded$qc,file.path(destination,"full_qc.tsv"))
    readr::write_tsv(decoded$lengths,file.path(destination,"lengths.tsv"))
  } else {
    paths <- file.path(local,sample_id,paste0("ena_R",1:2,".fastq.gz"))
    stopifnot(all(file.size(paths) == as.numeric(strsplit(row$fastq_bytes,";",fixed = TRUE)[[1]])),
              all(tools::md5sum(paths) == strsplit(row$fastq_md5,";",fixed = TRUE)[[1]]))
  }
  readr::write_tsv(first_pairs(paths),file.path(destination,"sample_qc.tsv"))
  result <- align_public(paths,destination,scratch,fans)
  print(result$assigned)
  if (fans) {
    stopifnot(result$assigned[3] >= 3*result$assigned[2])
    count_fans(file.path(destination,"Aligned.out.bam"),destination,scratch)
  }
} else cat("Archive and FASTQ pair absent. Use the retained STAR output in 16c.\n")
