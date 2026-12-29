# 29_within_rna/section_29r02_recount_pairs.R
# How many nuclear RNA pairs remain inside one tenth and one chromatin block?
# Unit    A query name in a stranded adult STAR library, with two aligned mates.
# Inputs  29r01 within.saf, 17b pair definitions, 34a library map and 14 adult BAMs.
# Outputs 29_within_rna/pairs/ full counts and input records by library.
# From research/R in cleave run
# Rscript 29_within_rna/section_29r02_recount_pairs.R

suppressPackageStartupMessages({library(Rsamtools); library(cigarillo)})
source("17_introns/paired_alignments.R")
out <- "29_within_rna/pairs"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
annotation_file <- "29_within_rna/tables/within.saf"
annotation <- read.delim(annotation_file)
samples <- read.delim("34_regional/tables/rna_bin_library_map.tsv")
adult <- read.delim("29_polycomb/tables/window_rna/window_rna_metadata.tsv")
prior <- read.delim("17_introns/tables/intron_pairs_depth.tsv")
sizes <- read.delim("04_reference/tables/sequence.tsv")
chromosomes <- paste0("chr",1:19)
fields <- c("sense","opposite","soft_clipped","insertion","overlap","no_clip_or_insertion")
selected <- Sys.getenv("BAP1_RNA_SAMPLES","")

# 29r02.1  Align samples and encode each original tenth plus its new block ----
# Reuse the actual 17b BAMs and pair-assignment functions. The first
# occurrence of a label determines output row order. Its pieces can
# be disjoint, but they must refer to the same gene strand.
samples <- samples[match(adult$sample,samples$te_sample),]
stopifnot(identical(samples$public_name,prior$sample),identical(samples$path,prior$bam),
          identical(samples$public_name,adult$sample),nrow(samples)==14L,
          all(samples$sex==adult$sex & samples$age_days==adult$age_days))
labels <- unique(annotation$GeneID)
annotation$code <- match(annotation$GeneID,labels)
plus <- annotation$Strand[match(labels,annotation$GeneID)]=="+"
stopifnot(all(plus[annotation$code]==(annotation$Strand=="+")))
pieces <- split(annotation,annotation$Chr)
segmentation <- digest::digest(file=annotation_file,algo="sha256")
print(head(pieces[["chr1"]]))
print(samples[,c("public_name","accession","sex","age_days","collection_date")])

# 29r02.2  Trace a whole library one chromosome at a time ----
# Both mates must be unique and unspliced. Every reference-aligned
# block of both mates must fit the same label. At least one mate
# reaches MAPQ 30. The strand of the first mate determines orientation.
count_blocks <- function(i) {
  name <- samples$public_name[i]
  bam <- samples$path[i]
  index <- idxstatsBam(bam)
  mapped <- sum(index$mapped)
  records <- mapped+sum(index$unmapped)
  observed <- index$seqlength[match(chromosomes,index$seqnames)]
  expected <- sizes$length[match(chromosomes,sizes$chrom)]
  stopifnot(all(observed==expected),records==prior$n[i],mapped==prior$mapped[i],
            file.size(bam)==prior$bytes[i])
  bam_hash <- digest::digest(file=bam,algo="sha256")
  counts <- matrix(0L,length(labels),length(fields),dimnames=list(labels,fields))
  eligible <- 0
  for (j in seq_along(chromosomes)) {
    chr <- chromosomes[j]
    reads <- read_chromosome(bam,chr,observed[j])
    pairs <- pair_indices(reads)
    blocks <- aligned_blocks(reads)
    label <- intron_assignment(reads,blocks,pieces[[chr]])
    eligible <- eligible+sum(!is.na(label))
    selected_pairs <- count_intronic_pairs(reads,pairs,label,plus)
    counts <- counts+selected_pairs
    cat(format(Sys.time(),tz="UTC"),name,chr,sum(!is.na(label)),"eligible reads,",
        sum(selected_pairs[,1:2]),"assigned pairs\n")
  }
  assigned <- sum(counts[,1:2])
  stopifnot(eligible<=prior$eligible[i],assigned<=prior$assigned[i],
            all(counts[,"no_clip_or_insertion"]<=counts[,"sense"]))
  # Clips, insertions and mate overlap can co-occur. Each is counted
  # only among sense fragments. Keep all six columns for reinspection.
  path <- file.path(out,paste0(name,".tsv"))
  write.table(data.frame(GeneID=labels,counts),path,sep="\t",quote=FALSE,row.names=FALSE)
  result <- data.frame(sample=name,bam=bam,digest=bam_hash,bytes=file.size(bam),
    segmentation=segmentation,n=records,mapped=mapped,eligible=eligible,assigned=assigned,
    old_assigned=prior$assigned[i],sha=digest::digest(file=path,algo="sha256"))
  write.table(result,file.path(out,paste0(name,"_depth.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
  result
}

# 29r02.3  Process all libraries or rerun one by its exact public name ----
# Set BAP1_RNA_SAMPLES to a comma-separated list for a partial recount.
# Section 29r03 requires all 14 products to have the same segmentation.
ids <- seq_len(nrow(samples))
if (nzchar(selected)) ids <- match(strsplit(selected,",",fixed=TRUE)[[1L]],samples$public_name)
stopifnot(!anyNA(ids),!anyDuplicated(ids))
for (i in ids) {
  measured <- count_blocks(i)
  print(measured[,c("sample","n","eligible","assigned","old_assigned")])
  gc()
}
cat("Saved",length(ids),"library count tables in",out,"\n")
